"""Recompute velocity *changes* on the public CCF arrays of HIP 54597.
Use only the integrated profile, not its pipeline velocity, to register a
common profile. Wavelength subsets and CCF models are sensitivity checks.
"""
from select_list import *
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import numpy as np,sys,os
F=P/'esovel'
def norm(z):
    return z/np.nanpercentile(z,90.,axis=-1,keepdims=True)
def register(v,x,fun,r,mode):
    # v and x already centered, normalized. The fit is unweighted, as
    # cross-correlation bins have strong, unknown inter-bin covariance.
    z=abs(v)<r
    q=v[z];d=x[z]
    def model(p):
        c=np.column_stack([np.ones(len(q)),fun((q-p[0])/(1.+p[1]))])
        if mode=='slope':c=np.column_stack([c,q])
        return c@np.linalg.lstsq(c,d,rcond=None)[0]
    sol=least_squares(lambda p:d-model(p),[0.,0.],bounds=([-.8,-.25],[.8,.25]),xtol=1.e-12,gtol=1.e-12)
    return sol.x[0]*1.e3,sol.x[1]*1.e3,np.std(sol.fun)
def gaussian(v,y,R,k):
    m=abs(v)<R
    d=v[m];t=y[m]
    model=lambda p:p[0]-p[1]*np.exp(-.5*((d-p[2])/p[3])**2)
    fit=least_squares(lambda p:t-model(p),[1.,.40,0.,k],bounds=([.6,.05,-1.,1.],[1.4,1.,1.,7.]),xtol=1.e-13,gtol=1.e-13)
    return fit.x[2]*1.e3,fit.x[3]*2.35482,fit.x[1]/fit.x[0],np.std(fit.fun)
def run(group):
    name=group.split('_')[0]
    A=[r for r in rd(F/'primary.csv')if r['label']==name and (r['use']=='1'if '_'not in group else r['variant']=='tell')]
    x=[];grids=[]
    V=51.73
    with np.load(F/f'ccf_{name}.npz') as ar:
        for r in A:
            k=r['src']+('_'+r['variant']if name!='Hlate'else '')
            q=ar[k].astype(float)
            x.append(q);v=ar[k+'_v'].astype(float)-V;grids.append(v)
            assert abs(v[q[-1].argmin()])<1. and np.isfinite(q[-1]).all()
    X=np.array(x)
    Z=np.linspace(-17.,17.,341)
    scale=4.5 if group=='NIR'else 2.55
    # The five subsets are made of contiguous order groups with similar
    # continuum flux across the visits. Compare with an equal-order sum
    # as well as with the archived integrated CCF.
    raw=np.nanmedian(X[:,:-1],axis=2)
    portion=np.nanmedian(raw/np.nanmedian(X[:,[-1]],axis=2),axis=0)
    keep=(portion>np.nanmax(portion)*.018)&(np.nanmin(raw,axis=0)>0.)
    keep&=np.all(np.isfinite(X[:,:-1]),axis=(0,2))
    g=np.maximum(portion,0.)
    g[~keep]=0.
    cats=np.floor(5.*(np.cumsum(g)-.5*g)/g.sum())
    out=[]
    for label in ['all','selected','equal']+[str(i)for i in range(5)]:
        chosen=keep.copy()
        if label.isdigit():chosen&=cats==int(label)
        if label=='all':
            U=norm(X[:,-1]);chosen[:]=True
        else:
            S=X[:,:-1][:,chosen]
            U=norm(norm(S).mean(1) if label=='equal'else S.sum(1))
        assert chosen.sum()>=1
        temp=np.median([CubicSpline(v,s)(Z)for v,s in zip(grids,U)],axis=0)
        fn=CubicSpline(Z,temp)
        for k,(a,d,v)in enumerate(zip(A,U,grids)):
            region=15. if name=='NIR'else 10.
            mu,w,contrast,err=gaussian(v,d,region,scale)
            rv,delta,rr=register(v,d,fn,region,'flat')
            ctrl,dd,rr2=register(v,d,fn,region,'slope')
            narrow,dw,rr3=register(v,d,fn,.65*region,'flat')
            out.append(dict(label=label,group=group,idx=k,src=a['src'],bjd=a['bjd'],rv=a['vm_s'],noise=a['sm_s'],version=a['version'],
                   n=int(chosen.sum()),mean=np.where(chosen)[0].mean(),gauss=mu+V*1000.,width=w,contrast=contrast,err=err,diff=rv,
                   stretch=delta,rmad=rr,affine=ctrl,narrow=narrow,errlin=rr2,errshort=rr3))
    for k in ['all','selected','equal','0','1','2','3','4']:
        rows=[r for r in out if r['label']==k]
        y=np.array([float(r['rv'])for r in rows])
        for nm in ['gauss','diff','affine','narrow']:
            z=np.array([r[nm]for r in rows])-y
            for r,x in zip(rows,z-np.median(z)):r[nm+'_res']=x
    save(F/f'profiles_{group}.csv',out)
    print(group,len(A),len(out),np.median(np.abs([r['diff_res']for r in out if r['label']=='all'])))
if __name__=='__main__':run(['ESP','NIR','Hlate','ESP_tell'][int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
