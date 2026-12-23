"""Diagnostic only. Estimate persistent FoV offsets on training groups and score unseen pairs."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import gzip, json, sys, zipfile, hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from gaiamock import dr4
def val(m,k):
    x=m.get(k)
    return np.nan if x is None else float(x)

def make(source,d):
    m=d['metadata']; z=d['summary']; ep=d['epochs']
    t,psi,pf,y,se=[np.asarray(ep[k],float) for k in ['t_ast_yr','psi','plx_factor','ast_obs','ast_err']]
    if len(t)<30 or np.ptp(t)<1: return []
    tid=np.asarray(ep['transit_id'],np.int64)
    ix=np.argsort(t)
    t,psi,pf,y,se,tid=[col[ix] for col in [t,psi,pf,y,se,tid]]
    sigma=se*z['k']
    assert np.isfinite([t,psi,pf,y,sigma]).all() and np.min(sigma)>0
    inputs=dr4.perspective_inputs({k:val(m,k) for k in ['rv_used_in_astrometry','radial_velocity','radial_velocity_error','parallax','pmra','pmdec']})
    if inputs is not None:
        y-=dr4.perspective_correction(t,psi,pf,**inputs)
    col=val(m,'bp_rp')
    T=dr4.field_template(t,tid,col)
    f=(tid>>15)&1
    u=(4-((tid>>12)&7)+((tid&4095)-1000)/2000)/3.5
    s,c=np.sin(psi),np.cos(psi)
    X=np.column_stack([s,c,pf,t*s,t*c])
    # An entire connected group is withheld at once. Never split the two FoVs.
    groups=np.cumsum(np.r_[False,np.diff(t)*365.25>0.3])
    pairs=[]
    i=0
    while i<len(t)-1:
        j=i+1
        if groups[i]==groups[j] and f[i]!=f[j] and np.cos(psi[i]-psi[j])>np.cos(.02):
            pairs.append((i,j) if f[i]==0 else (j,i))
            i+=2
        else:i+=1
    if not pairs: return []
    pairs=np.array(pairs)
    rows=[]
    for b in range(3):
        train=(groups%3!=b)
        idx=pairs[(groups[pairs[:,0]]%3)==b]
        if not len(idx) or train.sum()<20:continue
        w=1/sigma[train]
        def resid(A):
            coef,_,rank,_=np.linalg.lstsq(A[train]*w[:,None],y[train]*w,rcond=None)
            if rank<A.shape[1]:return None
            return y-A@coef
        r0=resid(X)
        if r0 is None:continue
        Z=dr4.template_score(*[a[train] for a in [t,psi,pf,y,sigma,T]])
        use=bool(np.isfinite(Z) and abs(Z)>=4)
        r1=resid(np.column_stack([X,T])) if use else r0
        if r1 is None:continue
        # For each target, independently fit the five parameters and optional published
        # template, using only training groups. Reduce correlated visit pairs to group medians.
        tr=pairs[train[pairs[:,0]]]
        a,h=tr.T
        gid=groups[a]
        meds=np.array([np.median(r1[a[gid==g]]-r1[h[gid==g]]) for g in np.unique(gid)])
        n=len(meds)
        centre=np.median(meds) if n>=5 else 0.
        scale=max(1.4826*np.median(np.abs(meds-centre)), np.median(np.hypot(sigma[a],sigma[h]))) if n>=5 else np.inf
        offset=centre if n>=5 and abs(centre)>=4*1.2533*scale/np.sqrt(n) else 0.
        for a,h in idx:
            rows.append((str(z['region']),int(source),b,z['G'],use,r0[a]-r0[h],r1[a]-r1[h],offset,n,val(m,'ruwe'),val(m,'ipd_gof_harmonic_amplitude')))
    return rows

def main():
    from paired import evaluate
    path=Path(sys.argv[1])
    with zipfile.ZipFile(path) as z:
        raw=z.read("gjcc06/v06/external/field/SB.json.gz")
    data=json.loads(gzip.decompress(raw))
    out=[]
    for s,d in data.items():out.extend(make(s,d))
    df=pd.DataFrame(out,columns='region source_id fold G selected d5 dbase offset ntrain ruwe harmonic'.split())
    assert len(df)==194894 and df.source_id.nunique()==6243
    assert abs(df.dbase.abs().mean()*1000-108.170942)<1.e-6
    df['persist']=df.dbase-df.offset
    df['flag']=df.offset!=0
    s=df.groupby('source_id').agg(region=('region','first'),G=('G','first'),ruwe=('ruwe','first'),harmonic=('harmonic','first'),median=('dbase','median'),n=('dbase','size'),flagged_pairs=('flag','sum'),base=('dbase',lambda x:x.abs().mean()),heldout=('persist',lambda x:x.abs().mean()))
    s['gain']=s.base-s.heldout
    s.sort_values('median').to_csv('star_diagnostic_mas.csv',float_format='%.8g')
    m=s['median']<-.4
    print('Tail',m.sum(),(s['median']>.4).sum(),s.groupby(m)[['ruwe','harmonic']].median(),flush=True)
    print('Flagged stars',(s.flagged_pairs>0).sum(),'pairs',df.flag.sum(),flush=True)
    use=df.groupby('source_id').flag.transform('any')
    metrics=[]
    for label,mask in [('full',df.G<16),('ruwe_le_1.4',df.ruwe<=1.4),('ruwe_gt_1.4',df.ruwe>1.4),('ruwe_gt_3',df.ruwe>3),('selected',df.selected),('unselected',~df.selected),('flagged fold',df.flag),('flagged stars',use)]:
        q=df.loc[mask]
        if q.region.nunique()==12:
            stats=evaluate(q,[('persist','dbase')],label)[0]
        else:
            stats=dict(sample=label,n_pairs=len(q),stars=q.source_id.nunique())
        stats['mae_uas']=q.persist.abs().mean()*1000
        stats['base_mae_uas']=q.dbase.abs().mean()*1000
        stats['contribution_total_uas']=(stats['base_mae_uas']-stats['mae_uas'])*len(q)/len(df)
        metrics.append(stats)
    pd.DataFrame(metrics).to_csv('diagnostic.csv',index=False,float_format='%.8f')
    print(pd.DataFrame(metrics).to_string(),flush=True)
if __name__=='__main__':main()
