"""Long-period RV sensitivity using the separate September 2026 Tau Ceti workspace."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from catalog import WORK,save

YEAR=365.25
PERIODS=np.unique(np.r_[5.,8.,10.,15.,20.,25.,30.,40.,50.,80.,100.,120.,
                       1./np.linspace(1./120,1./5,241)])
SEED=810242
N=10000

def regressors(sub,a,ins):
    cols=[np.ones(len(sub))]
    for item in a['activity_inventory']:
        if a['model']!='OU_activity' or item['instrument']!=ins or not item['used']:
            continue
        name=item['proxy']
        val=sub[name].values
        ok=np.isfinite(val)
        if name=='Sindex': ok &= val>0
        z=np.zeros(len(val))
        z[ok]=(val[ok]-val[ok].mean())/val[ok].std()
        for v in [z,(~ok).astype(float)]:
            if np.linalg.matrix_rank(np.column_stack(cols+[v]))==len(cols)+1:
                cols.append(v)
    return np.column_stack(cols)


def remove(q,x):
    return x-q@(q.T@x)


def prepare(path,variant,model,include20):
    file=path/'data'/variant/'nightly_activity.tsv'
    records=path/'results'/variant/model/'fits.json'
    a=json.loads(records.read_text())
    d=pd.read_csv(file,sep='\t')
    ins=a['instruments']
    if set(ins)!=set(d.instrument) or len(d)!=a['n']: raise ValueError('Mismatch with archived fit')
    base=a['with20_baseline'] if include20 else a['null']
    chunks=[]
    groups=[]
    ll=0.
    for i,k in enumerate(ins):
        f=d[d.instrument==k].sort_values('BJD')
        t=f.BJD.values
        y=f.RV.values
        v=(t-2457936.875)/YEAR
        j,u,lt=base['noise'][i]
        cov=np.diag(f.eRV.values**2+j*j)+u*u*np.exp(-abs(t[:,None]-t[None,:])/np.exp(lt))
        L=np.linalg.cholesky(cov)
        q,_=np.linalg.qr(solve_triangular(L,regressors(f,a,k),lower=True))
        angle=2*np.pi*(t-2457388.5)/(base['periods'][0] if include20 else 20.05255)
        trial=2*np.pi*v[:,None]/PERIODS
        B=np.column_stack([y,v,np.cos(angle),np.sin(angle),np.cos(trial),np.sin(trial)])
        Z=remove(q,solve_triangular(L,B,lower=True))
        res=Z[:,0]-(Z[:,2:4]@base['coefficients'] if include20 else 0.)
        ll+=-.5*(res@res+len(t)*np.log(2*np.pi)+2*np.log(L.diagonal()).sum())
        chunks.append(Z)
        groups.append(np.full(len(t),i))
    if abs(ll-base['loglike'])>2e-5: raise ValueError((variant,model,include20,ll,base['loglike']))
    info=dict(variant=variant,model=model,with20=include20,n=len(d),instr=len(ins),
              min_bjd=min(d.BJD),max_bjd=max(d.BJD),ll=ll,ll_error=ll-base['loglike'],
              rv_sha=hashlib.sha256(file.read_bytes()).hexdigest(),
              fit_sha=hashlib.sha256(records.read_bytes()).hexdigest())
    return np.vstack(chunks),np.concatenate(groups),ins,info


def project(z,g,include20,trend):
    d=z.copy()
    if trend=='separate':
        for i in np.unique(g):
            rows=g==i
            vec=z[rows,1]
            if len(vec)>1 and np.linalg.norm(vec)>1.e-8:
                q=vec[:,None]/np.linalg.norm(vec)
                d[rows]=remove(q,z[rows])
    cols=([1] if trend=='common' else [])+([2,3] if include20 else [])
    if cols: d=remove(np.linalg.qr(d[:,cols])[0],d)
    y=d[:,0]
    x=d[:,4:].reshape(len(d),2,-1).transpose(2,0,1)
    norm=x.transpose(0,2,1)@x
    cov=np.linalg.inv(norm)
    coeff=(cov@(x.transpose(0,2,1)@y)[:,:,None])[:,:,0]
    bank=x@np.linalg.inv(np.linalg.cholesky(norm).transpose(0,2,1))
    power=((bank.transpose(0,2,1)@y)**2).sum(1)
    if np.max(abs(power-np.sum((x@coeff[:,:,None])[:,:,0]**2,axis=1)))>1.e-5:
        raise ValueError('Quadratic form mismatch')
    return power,coeff,cov,bank


def null(bank):
    # Use the low-dimensional span of all trial sinusoids for a fast Gaussian test.
    A=bank.transpose(1,0,2).reshape(bank.shape[1],-1)
    w,v=np.linalg.eigh(A.T@A)
    keep=w>1.e-11
    Q=np.sqrt(w[keep,None])*v[:,keep].T
    if np.max(abs((Q**2).sum(0)-1.))>1.e-8: raise ValueError('Null compression failed')
    rng=np.random.default_rng(SEED)
    y=rng.standard_normal((N,Q.shape[0]))
    return np.max(((y@Q).reshape(N,-1,2)**2).sum(2),axis=1)


def screen(path,out=WORK/'rv_long'):
    out.mkdir(exist_ok=True,parents=True)
    sources,summary,spectra,drops=[],[],[],[]
    default=('primary','OU_activity',True)
    cases=[default,('primary','OU_activity',False),('primary','OU',True),
           ('primary','white',True)]
    cases+=[(label,'OU_activity',True) for label in
            ['drs','legacy_only','sa_uncertain','no_HARPS','no_ESPRESSO','modern_only','no_HIRES']]
    for case in cases:
        z,g,names,info=prepare(path,*case)
        sources.append(info)
        meta=dict(variant=case[0],model=case[1],with20=case[2])
        clean=remove(np.linalg.qr(z[:,2:4])[0],z) if case[2] else z
        trend_est,err=clean[:,0]@clean[:,1]/(clean[:,1]@clean[:,1]),1./np.linalg.norm(clean[:,1])
        for mode in ['none','common','separate']:
            p,b,c,bank=project(z,g,case[2],mode)
            k=int(p.argmax())
            if case==default:
                sim=null(bank)
                fap=float((1+np.sum(sim>=p[k]))/(N+1))
                np.save(out/f'maxima_{mode}.npy',sim)
                for i,name in enumerate(names):
                    keep=g!=i
                    alt=project(z[keep],g[keep],case[2],mode)[0]
                    drops.append(dict(trend=mode,dropped=name,period=PERIODS[alt.argmax()],
                                      gain=max(alt),gain_at_full_peak=alt[k]))
            else:
                fap=np.nan
            summary.append(dict(**meta,trend=mode,n=len(g),slope=trend_est,slope_err=err,
                                peak_yr=PERIODS[k],K=np.linalg.norm(b[k]),gain=p[k],conditional_p=fap))
            spectra.extend(dict(**meta,trend=mode,years=period,gain=power,
                              cos=u[0],sin=u[1],K=np.linalg.norm(u),c00=C[0,0],c11=C[1,1],c01=C[0,1])
                           for period,power,u,C in zip(PERIODS,p,b,c))
        print(case,'finished',flush=True)
    save(out,'inputs',sources)
    save(out,'summary',summary)
    save(out,'spectrum',spectra)
    save(out,'omissions',drops)
    print(pd.DataFrame(summary).query('trend=="common"').round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('rv_root',type=Path)
    p.add_argument('--out',type=Path,default=WORK/'rv_long')
    a=p.parse_args()
    screen(a.rv_root,a.out)
