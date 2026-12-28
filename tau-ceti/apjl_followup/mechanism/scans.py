"""Rebuild the accepted CCD table, keeping the Gaia field, row, AF strip and phase."""
from pathlib import Path
import sys, json, io, hashlib
import pandas as pd
import numpy as np
from windows import DATA, M, ROOT, CACHE, sample
EXT=ROOT/'magnitude_extension'
sys.path.insert(0,str(ROOT.parent/'independent_validation/epoch'))
from data import Epochs, array, TAU
TMP=CACHE.parent
KEYS=dict(source_id=str,transit_id=str,solution_id=str)
SKY=['east','north','pm1','pm2','pf']
def tab(p):return pd.read_csv(p,sep='\t',dtype=KEYS)
def load(k):return tab(DATA/(k+'.tsv'))
def save(k,d):
    df=pd.DataFrame(d)
    df.to_csv(DATA/(k+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.13g')
    return df
def band(G):
    return np.array(['very','near1','near2','edge','mid','onset','dim'])[np.searchsorted([2.81,3.31,3.81,4.,5.,6.],G,side='right')]
def plan():
    orig=tab(ROOT/'out/field_coverage.tsv').query('status=="ok"')
    meas=tab(ROOT/'out/field_measurements.tsv').query('method=="median"')
    f=orig.merge(meas[['source_id','offset']],on='source_id',validate='1:1')
    a=f[['source_id','G','color','plx','rv','ruwe','visits','ccd','offset','batch']].assign(role='field')
    b=tab(EXT/'data/field_stars.tsv').query("band==6 and status=='ok'")
    roster=tab(EXT/'data/field_roster.tsv')
    b=b.merge(roster[['source_id','parallax','radial_velocity','ruwe']],on='source_id',validate='1:1')
    b=b.rename(columns=dict(parallax='plx',radial_velocity='rv',packet='batch',accepted='ccd',median_offset='offset')).assign(role='control')
    b=b[a.columns]
    c=tab(ROOT/'out/orbits.tsv').iloc[:8][['source_id','label']]
    orig=pd.read_csv(ROOT/'raw/bright6.csv',dtype=KEYS)
    c=c.merge(orig[['source_id','phot_g_mean_mag','bp_rp','parallax','ruwe']],on='source_id',validate='1:1')
    c=c.rename(columns=dict(phot_g_mean_mag='G',bp_rp='color',parallax='plx')).assign(role='case',batch='case',rv=0.)
    c.loc[c.source_id==TAU,['plx','rv']]=[273.8097,-16.597]
    t=pd.concat([c,a,b],ignore_index=True)
    t[['plx','rv']]=t[['plx','rv']].fillna(0)
    assert (len(a),len(b),len(c))==(471,92,8) and t.source_id.is_unique
    t['sid']=np.arange(len(t))
    t['band']=band(t.G)
    t['img']=t.source_id.map({s:k for k,ids in sample().items() for s in ids}).fillna('')
    t.loc[t.role=='case','img']='case'
    t['fold']=[int(hashlib.sha256(('ccd28/'+sid).encode()).hexdigest()[:10],16)%5 for sid in t.source_id]
    return t

def packet(key,role):
    if role=='case':
        prev=ROOT.parent
        pts={}
        for j,s in enumerate(tab(ROOT/'out/orbits.tsv').source_id[:8]):
            p=prev/'independent_validation/mirror/esa_tau.csv' if j==0 else prev/('validation/work/bright' if j>=5 else 'validation/work')/(s+'.csv')
            pts[s]=pd.read_csv(p,dtype=str)
        return pts
    q=pd.read_csv((EXT if role=='control' else ROOT)/'raw'/key,dtype=str)
    assert not q.duplicated(['source_id','transit_id']).any()
    return dict(tuple(q.groupby('source_id')))

def star(row,blob):
    d=Epochs(io.BytesIO(blob.to_csv(index=False,lineterminator='\n').encode()),row.source_id,plx=row.plx,rv=row.rv)
    j,k=np.where(d.mask)
    _,res,_,acc=d.reduce()
    y=acc['median']*1e3
    X=np.c_[d.h,np.ones(len(y))]
    b=np.linalg.lstsq(X,y,rcond=None)[0][-1]
    diff=b-row.offset
    if row.role!='case':
        assert abs(diff)<1.e-5 and len(j)==row.ccd and len(d.ids)==row.visits,(row,diff)
    info=dict(visits=len(y),ccd=len(j),offset=b,g4=np.mean(d.gate[j,k]==4),saturated=np.mean(d.sat[j,k]),
              multipeak_n=int(d.d.multipeak.sum()),blend_n=int(d.d.blended.sum()),check_delta=diff)
    v=pd.DataFrame(d.h,columns=SKY)
    v=v.assign(sid=row.sid,transit_id=d.ids,year=d.time,group=d.groups,fov=d.fov,row=d.row,
               g_ipd=d.d.g_mag.values,nu=d.d.nu_eff_used_in_astrometry.values,nu_err=d.d.nu_eff_error.values,
               rate=d.d.ac_rate.values,zeta=d.d.zeta.values,peak=d.d.multipeak.values,blend=d.d.blended.values,
               orig=y,orig_weighted=acc['weighted']*1e3)
    c=pd.DataFrame(dict(idx=j,af=k+1,gate=d.gate[j,k],sat=d.sat[j,k],al=res[j,k]*1e3,
         formal=d.err[j,k]*1e3,centroid=d.y[j,k]))
    for col,name in [('phase','sub_pixel_coord'),('colal','colour_factor_al'),('ci','source_dist_to_last_ci'),
                     ('mu','mu'),('ipd_err','ipd_error_al'),('ac','calculated_pos_ac')]:
        c[col]=array(getattr(d.d,name))[j,k]
    c['af']=c.af.astype('int8')
    assert c.gate.notna().all()
    c['gate']=c.gate.astype('int8')
    return info,v,c

def pack(f,x):
    # Local temporary cache only. Always produced from audited DR4 rows above.
    cols={k:(x[k].to_numpy().astype('U') if x[k].dtype==object else x[k].to_numpy()) for k in x}
    import tempfile
    target=TMP/(f+'.npz')
    with tempfile.NamedTemporaryFile(dir=target.parent,suffix='.npz',delete=False) as temp:
        np.savez_compressed(temp,**cols)
    Path(temp.name).replace(target)
def unpack(name):
    with np.load(TMP/(name+'.npz'),allow_pickle=False) as f:return pd.DataFrame({k:f[k] for k in f.files})
def build():
    t=plan()
    visits=[];ccds=[];n=0
    for (role,k),z in t.groupby(['role','batch'],sort=False):
        p=packet(k,role)
        for rec in z.itertuples():
            info,v,c=star(rec,p[rec.source_id])
            c['idx']+=n;n+=len(v)
            for col,val in info.items():t.loc[rec.sid,col]=val
            visits.append(v);ccds.append(c)
        if len(visits)%50<12:print('Reconstructed stars',len(visits))
    v=pd.concat(visits,ignore_index=True)
    d=pd.concat(ccds,ignore_index=True)
    d['idx']=d.idx.astype('int32')
    assert not v.duplicated(['sid','transit_id']).any() and np.array_equal(np.unique(d.idx),v.index)
    assert set(v.fov)=={1,2} and set(v.row)==set(range(1,8))
    labels=t.role.reindex(v.sid).values
    sub=d[labels[d.idx]=='case'].copy()
    sub['transit_id']=v.transit_id.iloc[sub.idx].values
    sub['source_id']=t.source_id.iloc[v.sid.iloc[sub.idx]].values
    ref=tab(ROOT/'out/ccd_diagnostics.tsv').merge(sub,on=['source_id','transit_id','af'],validate='1:1')
    assert len(ref)==len(sub)==5009
    np.testing.assert_allclose(ref.residual,ref.al,atol=1.e-5,rtol=1.e-10)
    print('Scans/CCDs',len(v),len(d),'max field difference',abs(t.check_delta).max())
    print(t.groupby(['role','band']).agg(n=('G','size'),visits=('visits','sum'),CCDs=('ccd','sum'),gate=('g4','mean'),sat=('saturated','mean')).round(5))
    print('NaNs in CCD columns',d.isna().sum().to_dict())
    print('NaNs in visit columns',v.isna().sum().to_dict())
    p=v.groupby('sid')
    t=t.join(p.agg(g_model=('g_ipd','median'),g_std=('g_ipd','std'),nu=('nu','median'),nu_err=('nu_err','median')))
    save('stars',t)
    pack('ccd',d);pack('visits',v)
    print('Finished CCD and transit tables.')
def read():
    return load('stars'),unpack('visits'),unpack('ccd')
if __name__=='__main__':build()
