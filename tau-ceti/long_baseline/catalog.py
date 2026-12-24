"""Target catalogue comparisons and normalization of the independent bright-star field."""
from pathlib import Path
import csv
import json
import numpy as np
import pandas as pd
from motion import (RV,AU,gaia,hip1,hip2,legacy,basis,endpoint,compare,stats,
                    constant_accel,residual,transport)

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
WORK=ROOT/'work'
TAU='2452378776434477184'
DR2='2452378776434276992'
Z=['h_e','h_n','g_e','g_n','plx']
C=['c'+str(i)+str(j) for i in range(5) for j in range(i+1)]

def save(out,key,data):
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(data).to_csv(out/(key+'.tsv'),sep='\t',index=False,float_format='%.13g')

def vizier(name):
    lines=[line for line in (WORK/name).read_text().splitlines()
           if line.strip() and not line.startswith('#')]
    head=lines[0].split('\t')
    rows=[dict(zip(head,[x.strip() for x in line.split('\t')])) for line in lines[3:]]
    if len(rows)!=1 or rows[0]['HIP']!='8102': raise ValueError('Check VizieR response')
    return rows[0]

def read(name):
    with (WORK/name).open() as f:
        row,=csv.DictReader(f)
    return row

def sources():
    h=read('hip2_esa.csv')
    if h['hip']!='8102': raise ValueError('Wrong Hipparcos ID')
    raw=hip2(h)
    hh={'Hip2':raw,'Hip1':hip1(vizier('hip1.tsv')),'Hip2_U':hip2(h,True),
        'legacy_no_floor':legacy(raw),'legacy_floor':legacy(raw,2.16)}
    gg={}
    for n in [2,3,4]:
        row=read(f'dr{n}.csv')
        if row['source_id']!=(DR2 if n==2 else TAU): raise ValueError('Wrong Gaia ID')
        gg['DR'+str(n)]=gaia(row)
    return hh,gg


def target(out=OUT):
    hh,gg=sources()
    solution,checks,acc,table=[],[],[],[]
    for label,obj in {**hh,**gg}.items():
        names=['ra','dec','plx','pmra','pmdec']
        solution.append(dict(label=label,epoch=obj.epoch,**dict(zip(names,obj.v)),
                        **dict(zip(['sig_'+k for k in names],np.sqrt(np.diag(obj.cov))))))
    for release,g in gg.items():
        for scenario,h in hh.items():
            dt=g.epoch-h.epoch
            ph,pg,q=endpoint(h.v,g.v,dt)
            r,c=compare(h,g)
            table.append(dict(release=release,scenario=scenario,baseline=dt,
                             **dict(zip(Z,r)),**dict(zip(C,c[np.tril_indices(5)]))))
            acc.append(dict(release=release,scenario=scenario,**constant_accel(r,c,dt)))
            for key,sl,b in [('Hip',slice(0,2),ph),('Gaia',slice(2,4),pg)]:
                values=stats(r[sl],c[sl,sl])
                checks.append(dict(release=release,scenario=scenario,endpoint=key,
                         expected_pmra=b[0],expected_pmdec=b[1],**values,
                         v_m_s=values['amplitude']*AU*1000/g.v[2],
                         plx_delta=r[4],plx_sigma=np.sqrt(c[4,4])))
    d=vizier('hgca_1.tsv')
    if d['Gaia']!=TAU: raise ValueError('HGCA identifier mismatch')
    hgca={k:float(d[k]) for k in d if k.startswith(('pm','e_pm','chi2','Epoch','dpm'))}
    hgca['p']=np.exp(-hgca['chi2']/2)
    hgca['east']=hgca['pmRA']-hgca['pmRAhg']
    hgca['north']=hgca['pmDE']-hgca['pmDEhg']
    save(out,'published_hgca',[hgca])
    save(out,'solutions',solution)
    save(out,'endpoints',checks)
    save(out,'residual_cov',table)
    save(out,'acceleration',acc)
    g,h=gg['DR4'],hh['Hip2']
    pm=g.v[3:]-h.v[3:]
    dt=g.epoch-h.epoch
    ph,pg,q=endpoint(h.v,g.v,dt)
    t=transport(h.v,g.v)
    items=[]
    for rv,srv in [(RV,0.),(-16.68,.05),(RV,1.),(RV-1,0.),(RV+1,0.),(0.,0.)]:
        r,c=compare(h,g,rv,srv)
        items.append(dict(rv=rv,rv_sigma=srv,**stats(r[2:4],c[2:4,2:4])))
    save(out,'perspective',items)
    summary=dict(raw_pm_difference=pm.tolist(),geometric_change=(pg-ph).tolist(),
                 expected_pm_change_common_basis=(pg-t@ph).tolist(),
                 measured_pm_change_common_basis=(g.v[3:]-t@h.v[3:]).tolist(),
                 distance_ratio_H_over_G=q,delta_epoch=dt,
                 target_pm4_chord=pg.tolist(),target_pmH_chord=ph.tolist())
    (out/'geometry.json').write_text(json.dumps(summary,indent=2)+'\n')
    return pd.DataFrame(checks)


def field(out=OUT):
    a=pd.read_csv(ROOT/'field.tsv',sep='\t',dtype={'dr3_source_id':str})
    a=a[a.subset!='target']
    hi=pd.concat([pd.read_csv(f) for f in sorted(WORK.glob('h2s*.csv'))])
    ga=pd.concat([pd.read_csv(f,dtype={'source_id':str}) for f in
                  [WORK/'controls.csv']+sorted(WORK.glob('g4s*.csv'))])
    def index(d,k,allowed):
        if d[k].duplicated().any() or not set(d[k]).issubset(allowed):
            raise ValueError(f'Unexpected or duplicate {k}')
        return d.set_index(k).to_dict('index')
    hips=index(hi,'hip',set(a.hip_id))
    gaias=index(ga,'source_id',set(a.dr3_source_id))
    records=[]
    for row in a.itertuples():
        h=hips.get(row.hip_id)
        g=gaias.get(row.dr3_source_id)
        data=dict(hip=row.hip_id,source_id=row.dr3_source_id,subset=row.subset)
        records.append(data)
        if h is None or g is None:
            data.update(status='no_hip' if h is None else 'no_gaia')
            continue
        data.update(G=g['phot_g_mean_mag'],ruwe=g['ruwe'],f2=h['f2'],sn=h['sn'],
                    solved=g['astrometric_params'],ra=g['ra'],dec=g['dec'],color=g['bp_rp'])
        if int(h['sn'])%10!=5 or h['ntr']<=5:
            data.update(status='hip_type')
            continue
        if g['astrometric_params'] not in [31,95]:
            data.update(status='gaia_type')
            continue
        hh,gg=hip2(h),gaia(g)
        if np.isfinite(g['radial_velocity']):
            rv,srv,origin=g['radial_velocity'],g['radial_velocity_error'],'DR4'
        elif np.isfinite(row.rv_hgca):
            rv,srv,origin=row.rv_hgca,row.erv_hgca,'HGCA'
        else:
            rv,srv,origin=0.,50.,'missing'
        dt=gg.epoch-hh.epoch
        if dt!=26.25: raise ValueError('Unexpected epoch')
        bg=basis(*gg.v[:2])
        sep=np.linalg.norm(3600.*180/np.pi*(bg[1:]@basis(row.dr3_ra,row.dr3_dec)[0])
                           +gg.v[3:]*.001*(gg.epoch-2016.))
        data.update(rv=rv,srv=srv,rv_source=origin,match_arcsec=sep)
        if sep>1. or (basis(*hh.v[:2])[0]@bg[0])<.999:
            data.update(status='id')
            continue
        _,pg,_=endpoint(hh.v,gg.v,dt,rv)
        err=np.linalg.norm(pg-gg.v[3:])*dt/1000
        data.update(hip_match_arcsec=err)
        if err>1.:
            data.update(status='position')
            continue
        if not np.isfinite(srv): srv=50.
        z,c=compare(hh,gg,rv,srv)
        lz=residual(legacy(hh).v,gg.v,dt,rv)
        data.update(status='ok',**dict(zip(Z,z)),**dict(zip(C,c[np.tril_indices(5)])),
                    **dict(zip(['legacy_'+k for k in Z],lz)))
    save(out,'comparison_stars',records)
    return pd.DataFrame(records)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=OUT)
    args=p.parse_args()
    print(target(args.out).query("release=='DR4'")[['scenario','endpoint','east','north','p']].round(5))
    a=field(args.out)
    print(a.groupby(['subset','status']).size())
