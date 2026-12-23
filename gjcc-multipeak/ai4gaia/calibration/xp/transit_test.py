"""Propagate source-level predictions to held-out individual transits. Fits do not use the held-out groups."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import gzip,sys,zipfile,json
import numpy as np,pandas as pd
from gaiamock import dr4
D=Path(__file__).resolve().parent
x=pd.read_csv(D/'amplitudes.csv',dtype={'region':str}).set_index('source_id')
with zipfile.ZipFile(sys.argv[1]) as z:
    data=json.loads(gzip.decompress(z.read('gjcc06/v06/external/field/SB.json.gz')))
out=[]
for sid,v in x.iterrows():
    d=data[str(sid)];e=d['epochs'];m=d['metadata']
    t,p,pf,y,se=[np.asarray(e[k],float) for k in ['t_ast_yr','psi','plx_factor','ast_obs','ast_err']]
    assert (np.diff(t)>=0).all()
    sig=se*d['summary']['k']
    a=dr4.perspective_inputs({k:float(m[k]) if m.get(k) is not None else np.nan for k in ['parallax','pmra','pmdec','radial_velocity','radial_velocity_error','rv_used_in_astrometry']})
    if a is not None:y-=dr4.perspective_correction(t,p,pf,**a)
    f=dr4.field_template(t,np.array(e['transit_id'],np.int64),v.colour)
    s,c=np.sin(p),np.cos(p);X=np.c_[s,c,pf,t*s,t*c]
    groups=np.cumsum(np.r_[False,np.diff(t)*365.25>.3])
    amp=np.array([0,v.broad,v.XP,v.placebo])
    Ys=y[:,None]-f[:,None]*amp
    res=[]
    for h in range(3):
        tr=groups%3!=h
        if tr.sum()<20 or tr.all():continue
        Z=dr4.template_score(*[a[tr] for a in (t,p,pf,y,sig,f)])
        A=np.c_[X,f] if abs(Z)>=4 else X
        coef,_,rank,_=np.linalg.lstsq(A[tr]/sig[tr,None],Ys[tr]/sig[tr,None],rcond=None)
        if rank<A.shape[1]:continue
        res.append(Ys[~tr]-A[~tr]@coef)
    assert len(res)>0
    a=np.abs(np.concatenate(res))*1e3
    # Paired parallax change from the all-transit single-star model, fixed template selection.
    use=abs(dr4.template_score(t,p,pf,y,sig,f))>=4
    A=np.c_[X,f] if use else X
    psol=np.linalg.lstsq(A/sig[:,None],Ys/sig[:,None],rcond=None)[0][2]*1e3
    out.append([int(sid),v.region,v.G,m.get('ruwe'),len(a),*a.mean(axis=0),*np.median(a,axis=0),psol[2]-psol[0],psol[2]-psol[1]])
df=pd.DataFrame(out,columns=['source_id','region','G','ruwe','n','base','broad','XP','placebo','med_base','med_broad','med_XP','med_placebo','delta_plx_base','delta_plx_broad'])
df.to_csv(D/'individual.csv',index=False,float_format='%.10g')
out=[]
rng=np.random.default_rng(578)
for sn,m in [('all',df.G<16),('bright',df.G<14),('faint',df.G>=14),('RUWE_le1.4',df.ruwe<=1.4),('RUWE_gt1.4',df.ruwe>1.4)]:
    q=df.loc[m]
    for b in ['base','broad','placebo']:
        z=q[['XP',b]].mul(q.n,axis=0).groupby(q.region).sum().div(q.groupby('region').n.sum(),axis=0)
        ii=rng.integers(len(z),size=(20000,len(z)))
        v=100*(1-z.XP.to_numpy()[ii].mean(1)/z[b].to_numpy()[ii].mean(1))
        out.append(dict(group=sn,comparison=b,stars=len(q),n=q.n.sum(),better_regions=(z.XP<z[b]).sum(),better_stars=(q.XP<q[b]-1.e-7).sum(),mean_XP=z.XP.mean(),mean_base=z[b].mean(),gain_pct=100*(1-z.XP.mean()/z[b].mean()),lo=np.percentile(v,2.5),hi=np.percentile(v,97.5),median_star_difference=(q[b]-q.XP).median(),p50_abs_dplx_vs_base=q.delta_plx_base.abs().median(),p95_abs_dplx_vs_base=q.delta_plx_base.abs().quantile(.95)))
t=pd.DataFrame(out);t.to_csv(D/'transfer_to_transits.csv',index=False,float_format='%.8f')
print(t.round(5).to_string(index=False))
