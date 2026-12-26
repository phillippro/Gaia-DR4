"""Locked design, input checks, camera geometry and grouped forecasts."""
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
import sys,json,math
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
for d in ['training','epoch']:
    sys.path.insert(0,str(ROOT/d))
import models as orig
from models import (Pool,Star,read,digest,close,interval,rms,residual,errors,project,
    wave,kepler,folds_error,visit_features,star_features,GRID,TAU,BASIS,METHODS,Y,EPOCH,P,
    HKEYS,ZKEYS,BOOT,NTERM)
from data import Epochs
from calibrate import fit,SPECS,Spec,ALLZ
from apply import bias

I=ROOT/'inputs'
O=ROOT/'output'
OBS=ROOT/'observation'
BETA='4792774797545800832'
NAMES=['raw','G_only','old','visits','visits_G']
SPECS['visits_G']=Spec(nH=2,nZ=ALLZ)
TRAIN_SEED,TEST_SEED,INJECT_SEED=23122501,23122502,23122503
def store_table(key,val,d=O):
    d.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(val).to_csv(d/(key+'.tsv'),sep='\t',index=False,float_format='%.15g')
def dump(key,val,d=O):
    d.mkdir(parents=True,exist_ok=True)
    (d/(key+'.json')).write_text(json.dumps(val,indent=2,allow_nan=False,
                         default=lambda v:v.item() if hasattr(v,'item') else str(v))+'\n')
def table(key,d=O):
    return read(d/(key+'.tsv'))
def meta(key,d=O):
    return json.loads((d/(key+'.json')).read_text())
def sign_test(y):
    g=np.asarray(y)
    k=int((g>0).sum())
    n=int((g!=0).sum())
    return dict(positive=k,negative=n-k,ties=len(g)-n,
                sign_p=min(1.,2*sum(math.comb(n,i) for i in range(min(k,n-k)+1))/2**n))
def lock():
    for listname in ['locked','positive_lock']:
        for line in (ROOT/'checks'/(listname+'.sha256')).read_text().splitlines():
            sha,k=line.split()
            k=k.replace('../publication_test/','annual/').replace('../companion_calibration/','training/')
            assert digest(ROOT/k)==sha,k
    for file in ['next.tsv','next.json']:
        assert digest(I/file)==digest(ROOT/'annual/inputs'/file)
    assert digest(ROOT/'Replication.md')==digest(ROOT/'annual/Replication.md')
    a=table('next',I)
    assert len(a)==a.source_id.nunique()==48 and a.side.value_counts().to_dict()==dict(blue=21,red=27)
    old=table('stellar',ROOT/'training/inputs')
    assert set(a.source_id).isdisjoint(old.source_id) and BETA not in set(a.source_id)|set(old.source_id)
    assert set(meta('calibration',I)['training_source_ids'])==set(old[old.split=='train'].source_id)
    base=meta('metadata',ROOT/'annual/inputs')['parent_sha256']
    for f in (ROOT/'epoch').glob('*.py'):
        if f.name in base:assert digest(f)==base[f.name],f.name

def original():
    lock()
    p=Pool().stats(cv=False)
    a=table('training',ROOT/'annual/inputs')
    assert list(p.s.iloc[p.train].source_id)==list(a.source_id)
    for mi,m in enumerate(METHODS):close(p.al[p.train,0,mi],a[m+'_offset'].values)
    return p

def refit():
    """Paired whole-training-star draws. Test stars never enter this function."""
    p=original()
    idx=np.random.default_rng(TRAIN_SEED).choice(p.train,(BOOT,len(p.train)))
    assert set(idx.ravel()).issubset(set(p.train))
    values=[]
    params=[]
    old=table('coefficients',ROOT/'training/inputs')
    for m,method in enumerate(METHODS):
        for k in NAMES:
            pt=fit(p,m,k,p.train)
            b=np.vstack([fit(p,m,k,j) for j in np.array_split(idx,20)]) if k!='raw' else np.zeros((BOOT,NTERM))
            if k in ('old','visits'):
                expected=old[(old.method==method)&(old.name==k)].set_index('term').loc[HKEYS+ZKEYS]
                close(pt,expected.beta.values,1.e-9)
            lo,hi=interval(b)
            values.append(np.vstack([pt,b]))
            for j,t in enumerate(HKEYS+ZKEYS):
                params.append(dict(method=method,model=k,term=t,estimate=pt[j],lo=lo[j],hi=hi[j]))
            print('Training',method,k,pt[:3].round(3),flush=True)
    O.mkdir(exist_ok=True)
    np.savez_compressed(O/'refits.npz',b=np.array(values).reshape(2,len(NAMES),1+BOOT,NTERM))
    store_table('coefficients',params)
@lru_cache(None)
def models():
    a=np.load(O/'refits.npz')['b']
    assert a.shape==(2,len(NAMES),BOOT+1,NTERM) and np.isfinite(a).all()
    return a
def coefs(m,name):
    return models()[m,NAMES.index(name)]
def row_model(s,m):
    f=s.a.copy()
    f['G']=s.st.G
    f['color']=s.st.color
    cfg=meta('calibration',I)
    y=np.array([bias(z,cfg,METHODS[m]) for z in f.to_dict('records')])
    close(y,s.corr(coefs(m,'visits')[0]),1.e-8)
    return y

def epoch_star(sid,label,g,color,plx,velocity,hip,source):
    s=Epochs(source,sid,plx=plx,rv=velocity)
    v=s.reduce()[-1]
    a=pd.DataFrame(s.h,columns=BASIS)
    a['source_id']=sid
    a['transit_id']=s.ids
    a['group']=s.groups
    a['year_offset']=s.time
    a['fov']=s.fov
    a['row']=s.row
    a['ccd']=s.mask.sum(1)
    a['n_gate4']=(s.mask&(s.gate==4)).sum(1)
    a['n_sat']=(s.mask&s.sat).sum(1)
    for col in ['g_mag','ac_rate','zeta','multipeak','blended']:
        a[col]=s.d[col].to_numpy()
    for k in METHODS:a[k]=v[k]*1.e3
    fold=[]
    for group in np.unique(s.groups):
        w=s.reduce(s.groups!=group)[-1]
        fold.append(np.column_stack([w[k] for k in METHODS])*1.e3)
    st=SimpleNamespace(source_id=sid,hip_id=hip,G=g,color=color,parallax=plx,rv=velocity,split=label,
        n=len(a),raw=s.raw,groups=len(fold),nccd=int(s.mask.sum()),gate=float((s.gate[s.mask]==4).mean()),
        sat=float(s.sat[s.mask].mean()))
    return Star(st,a,int(hip),s.h,np.empty((len(a),0)),a[list(METHODS)].values,
                visit_features(a,g),star_features(g,color),s.groups,np.stack(fold))

def beta_star():
    a=pd.read_csv(ROOT/'raw/betapic.csv',dtype={'source_id':str}).iloc[0]
    assert a.source_id==BETA
    return epoch_star(BETA,'beta_pic',a.phot_g_mean_mag,a.bp_rp,a.parallax,a.radial_velocity,
                      27321,ROOT/'raw/betapic_epoch.csv')
def tau_star():
    p=Pool()
    s=p.stars[p.tau]
    t=epoch_star(TAU,'target',s.st.G,s.st.color,273.8097,-16.597,8102,ROOT/'mirror/esa_tau.csv')
    close(t.y,s.y)
    close(t.fold,s.fold)
    close(t.X,s.X)
    return t

def roster():
    sheet=table('roster',OBS)
    e=table('identities',I).drop(columns=['ra','dec','dr3_ra','dr3_dec'])
    u=sheet.merge(e,on=['source_id','side'],validate='one_to_one',how='left')
    assert len(u)==48 and u.hip_id.nunique()==48
    assert set(u.source_id)==set(table('next',I).source_id)
    u['hip_flag']=u.MultFlag.fillna('').str.strip().ne('')
    u['spec_flag']=u.SpType.str.contains(r'SB|\+',na=False)
    u['accel']=u.chisq.gt(5.991)
    u['HGCA_unavailable']=u.chisq.isna()
    u['NSS']=u.DR3_NSS.notna()
    u['cepheid']=u.HD.isin([37350,52973,84810,187929])
    orbit=['SB9','ORB6','planet_archive']
    caution=['hip_flag','spec_flag','WDS_close','NSS','accel','cepheid']
    u['orbit']=u[orbit].any(axis=1)
    u['warn']=u[caution].any(axis=1)
    u['screened']=~(u.orbit|u.warn|u.HGCA_unavailable)
    u['strict']=u.screened&~u.WDS_any
    u['historical_RV']=u.hip_id.isin(table('lick',I).hip_id)
    u['tier']=np.select([u.orbit,u.warn,u.HGCA_unavailable],['orbit','caution','unknown'],'screened')
    u['evidence']=['|'.join(k for k in orbit+caution+['HGCA_unavailable','WDS_any','historical_RV'] if r[k]) or 'no_hit' for _,r in u.iterrows()]
    return u

def cohort():
    u=roster()
    v=table('visits',OBS)
    stars=[]
    for r in u[u.status=='included'].itertuples():
        rv=r.radial_velocity if np.isfinite(r.radial_velocity) else 0.
        s=epoch_star(r.source_id,r.side,r.phot_g_mean_mag,r.bp_rp,r.parallax,rv,r.hip_id,
                    OBS/'cache'/(r.source_id+'.csv'))
        assert s.st.n==r.visits and s.st.groups==r.groups and s.st.nccd==r.ccd
        assert s.st.n>=30 and s.st.groups>=15 and s.st.gate>=.95
        a=v[v.source_id==s.sid]
        assert list(a.transit_id)==list(s.a.transit_id)
        cols=BASIS+list(METHODS)
        close(s.a[cols].values,a[cols].values)
        stars.append(s)
    assert set(v.source_id)==set(s.sid for s in stars)
    return stars

if __name__=='__main__':refit()
