"""Reduce DataLink packets without changing the original bright-star fits.

The alternate pipeline uses epoch.data.Epochs from the original project for
identical CCD selection. Truncated packets never count as observations. Each
completed package can be read independently, and an audit reports all failures.
"""
from pathlib import Path
import json,io,sys,csv,argparse
import numpy as np
import pandas as pd
from urllib.parse import parse_qs,urlsplit
from select_sample import read,save,digest,RAW,BASE,DATA,ROOT,epochs,G_BINS
from detector_pairs import METHODS,SKY,contrasts,order_stat
from directions import stats
sys.path.insert(0,str(BASE.parent/'independent_validation'/'epoch'))
sys.path.insert(0,str(BASE))
from bright_archive import table_map
from data import Epochs, table, array, median
from kepler import pal
from orbit_check import prediction,cosine
from field import estimate
from scipy.stats import spearmanr

def clean(x):
    return float(x) if np.isfinite(x) else 0.

def metadata():
    a=read(DATA/'sample.tsv')
    papers=[]
    for k in ('main','supp'):
        join=lambda part:pd.concat([read(p) for p in sorted(RAW.glob(k+'_'+part+'_*.csv'))])
        m=join('metadata')
        orb=join('elements')
        assert set(orb.source_id)==set(m.source_id)==set(a[a.run==k].source_id)
        papers.append(m.merge(orb,on='source_id',validate='one_to_one',suffixes=('','_orb')))
    d=pd.concat(papers,ignore_index=True).merge(a,on='source_id',validate='one_to_one',suffixes=('','_roster'))
    assert len(d)==576 and d.source_id.is_unique and d.has_epoch_astrometry.all()
    for field in ('phot_g_mean_mag','period'):
        np.testing.assert_allclose(d[field],d[field+'_roster'],rtol=1.e-10)
    dirs=read(DATA/'sky_directions.tsv').set_index('source_id').loc[d.source_id]
    for k in ('a_thiele_innes','b_thiele_innes','f_thiele_innes','g_thiele_innes','t_periastron','eccentricity','period'):
        np.testing.assert_allclose(d[k],dirs[k])
    d['S']=dirs.S.values
    return d

def ceval(t,X,o):
    q=pal(t*365.25,X,o.period,o.eccentricity,o.t_periastron)
    b=1.e3*np.array([o.b_thiele_innes,o.a_thiele_innes,o.g_thiele_innes,o.f_thiele_innes])
    v=q@b
    B=np.linalg.qr(X)[0]
    v5=v-B@(B.T@v)
    v4=v-B[:,:4]@(B[:,:4].T@v)
    d=-np.ones(len(t))
    d-=B@(B.T@d)
    sl=(v5@d)/(np.linalg.norm(d)*np.linalg.norm(v5))
    # Alternate implementation uses true anomaly, orbital angles and least squares.
    v_alt=prediction(t,X,o.period,o.eccentricity,o.t_periastron,o.inclination,o.pos_ascending_node,
                     o.arg_periastron,1.e3*o.semi_major_axis)
    c_alt=cosine(X,v_alt)
    if abs(sl-c_alt)>1.e-5:raise ValueError((o.name,sl,c_alt))
    return dict(C=sl,C_alt=c_alt,sky_diff=np.max(abs(v-v_alt)),
            loss=1.-v5@v5/(v4@v4),b_equivalent=-(d@v5)/(d@d),resid_rms=np.sqrt(np.mean(v5**2)))

def reduce_one(sid,row,packet,blob,role):
    # Account for every physical AF detector before the five-per-transit cut.
    ccd=table(io.BytesIO(blob),sid)
    flags=array(ccd.used_by_agis_al)==1
    n_agis=int(flags.sum())
    eligible=int(np.sum(flags.sum(1)>=5))
    info=dict(source_id=sid,role=role,packet=packet,G=row.phot_g_mean_mag,band=row.band,color=row.bp_rp,
              transits=len(ccd),visits=0,groups=0,accepted=0,status='insufficient',
              pre_cut=n_agis,catalog_good=int(row.catalog_good),
              params=int(row.params),count_delta=n_agis-int(row.catalog_good),
              uncut_targets=eligible,dropped=n_agis)
    if role=='orbit':info.update(run=row.run,period=row.period,center=row.center,S=row.S)
    if not eligible:
        # The original bright-star loader expects at least one accepted visit.
        return info,None
    e=Epochs(io.BytesIO(blob),sid,plx=clean(row.parallax),rv=clean(row.radial_velocity))
    X,t=e.h,e.time
    n=len(t)
    ng=len(set(e.groups))
    info.update(visits=n,groups=ng,accepted=int(e.mask.sum()),status='ok',dropped=n_agis-int(e.mask.sum()))
    assert n_agis>=info['accepted'] and n==eligible
    if n:
        info.update(f_sat=np.mean(e.sat[e.mask]),f_gate4=np.mean(e.gate[e.mask]==4),
                    med_gate=np.median(e.gate[e.mask]))
    if n<7 or np.linalg.matrix_rank(np.c_[X,np.ones(n)])!=6 or (role=='field' and (n<20 or ng<10)):
        info.update(status='insufficient')
        return info,None
    vv=pd.DataFrame(X,columns=SKY)
    vv['source_id']=sid
    vv['transit_id']=e.ids
    vv['year_offset']=e.time
    vv['fov']=e.fov
    vv['row']=e.row
    vv['group']=e.groups
    vv['ccd']=e.mask.sum(1)
    vv['sat']=(e.mask&e.sat).sum(1)
    vv['gate4']=(e.mask&(e.gate==4)).sum(1)
    factor=median(array(e.d.colour_factor_al),e.mask)
    vv['colour_factor']=factor
    free=np.c_[X,factor]
    v=e.reduce()[-1]
    for m in METHODS:vv[m]=v[m]*1.e3
    if role=='orbit':
        info.update(ceval(t,X,row))
        if np.isfinite(free).all() and np.linalg.matrix_rank(np.c_[free,np.ones(n)])==7:
            u=pal(t*365.25,X,row.period,row.eccentricity,row.t_periastron)
            v=u@np.array([row.b_thiele_innes,row.a_thiele_innes,row.g_thiele_innes,row.f_thiele_innes])
            info['C_color']=cosine(free,v)
        q=vv['pf'].to_numpy()
        x4=X[:,:4]
        p=q-x4@np.linalg.lstsq(x4,q,rcond=None)[0]
        v=prediction(t,X,row.period,row.eccentricity,row.t_periastron,row.inclination,row.pos_ascending_node,
                     row.arg_periastron,1.e3*row.semi_major_axis)
        info['parallax_leak_uas']=p@v/(p@p)
        info['parallax_oa_minus_single_pred_uas']=-info['parallax_leak_uas']
    else:
        result=estimate(X,e.groups,t*365.25,vv[METHODS].values)
        if np.isfinite(free).all() and np.linalg.matrix_rank(np.c_[free,np.ones(n)])==7:
            info['offset_color']=np.linalg.lstsq(np.c_[free,np.ones(n)],vv['median'].values,rcond=None)[0][-1]
        info.update({m+'_'+k:arr[j] for j,m in enumerate(METHODS) for k,arr in result.items()})
    return info,vv

def make_role(role,partial=False):
    if role=='orbit':
        x=metadata()
        roster=sorted(x.source_id)
        jobs={f'orbit_{j//12:02d}.raw':epochs(roster[j:j+12]) for j in range(0,len(roster),12)}
        save('epoch_catalog',x.sort_values('source_id'))
    else:
        x=read(DATA/'field_roster.tsv')
        x=x[x.use]
        jobs=json.loads((DATA/'field_jobs.json').read_text())
    if role=='orbit':
        single=read(DATA/'parallax_sample.tsv').rename(columns={'astrometric_n_good_obs_al_single':'catalog_good'})
    else:
        single=pd.concat([read(RAW/f'field_single_{j}.csv') for j in range(3)])
        single=single.rename(columns={'astrometric_n_good_obs_al':'catalog_good'})
    single=single.rename(columns={'astrometric_params':'params'})
    x=x.merge(single[['source_id','catalog_good','params']],on='source_id',how='left',validate='one_to_one')
    assert x.catalog_good.notna().all() and x.params.notna().all()
    m=x.set_index('source_id')
    assert m.index.is_unique
    records=[];tables=[]
    for f,url in sorted(jobs.items()):
        ids=parse_qs(urlsplit(url).query)['ID'][0].split(',')
        p=RAW/f
        if not p.is_file():
            if partial:continue
            raise FileNotFoundError(p)
        data=table_map(p.read_bytes(),ids)
        for sid in ids:
            info,visits=reduce_one(sid,m.loc[sid],f,data[sid],role)
            records.append(info)
            if visits is not None:tables.append(visits)
        if len(records)%60==0:print(role,len(records),'processed')
    a=pd.DataFrame(records)
    v=pd.concat(tables,ignore_index=True)
    assert a.source_id.is_unique and not v.duplicated(['source_id','transit_id']).any()
    matched=a[a.status=='ok'].set_index('source_id')
    assert (v.groupby('source_id').size().sort_index()==matched.visits.sort_index()).all()
    print(role,len(records),'sources',len(v),'visits',a.status.value_counts().to_dict())
    print('catalog count differences',a.count_delta.value_counts().to_dict(),'CCD loss',a.dropped.sum(),'of',a.pre_cut.sum())
    if role=='orbit':
        tab=stats(a,'C')
        print(tab[tab.center].round(3).to_string(index=False))
        print('worst |delta C|',abs(a.C-a.C_alt).max(),'worst |delta sky| (uas)',a.sky_diff.max())
        if not partial:save('scan_summary',tab)
    else:
        for k,q in a.groupby('band'):
            print('Field',k,len(q),q.median_offset.median())
    if partial:
        dest=ROOT/'tmp'
        dest.mkdir(exist_ok=True)
        a.to_csv(dest/('partial_'+role+'.tsv'),sep='\t',index=False)
        return
    assert set(a.source_id)==set(x.source_id)
    save(role+'_stars',a.sort_values('source_id'))
    save(role+'_visits',v)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['orbit','field'])
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    make_role(args.mode,args.partial)
