"""Blind period search and conditional orbit diagnostics for Gaia DR4 AL data.
Units are yr since J2017.5, rad, mas. No external catalogue period seeds for the blind search.
"""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from cooling import mass

def kepler(t,p,e,phi):
    mean=(t*(2*np.pi*365.25/p)+phi+np.pi)%(2*np.pi)-np.pi
    x=mean+0.85*e*np.sign(np.sin(mean))
    for _ in range(14):
        dx=(x-e*np.sin(x)-mean)/(1-e*np.cos(x))
        x-=dx
        if np.max(abs(dx))<1.e-11:break
    return np.cos(x)-e,np.sqrt(1-e*e)*np.sin(x)

def solve(A,y,mask):
    return np.linalg.lstsq(A[mask],y[mask],rcond=1.e-11)[0]
def design(D):
    t=D.t_ast_yr.values;ang=D.psi.values
    b=np.column_stack([np.sin(ang),np.cos(ang)])
    X=np.column_stack([b,D.plx_factor,t[:,None]*b])
    return X,b,t

def orbit_mat(v,base,b,t):
    x,z=kepler(t,np.exp(v[0]),v[1],v[2])
    return np.column_stack([base,b*x[:,None],b*z[:,None]])

def fit(p,e,phase,B,u,t,y,mask,lo,hi):
    def res(v):
        A=orbit_mat(v,B,u,t)
        return (A@solve(A,y,mask)-y)[mask]
    r=least_squares(res,[np.log(p),min(0.945,e),phase],bounds=([np.log(lo),0,-30],[np.log(hi),.95,30]),max_nfev=70,ftol=1.e-8)
    A=orbit_mat(r.x,B,u,t)
    p=solve(A,y,mask)
    a=np.linalg.svd(p[-4:].reshape(2,2),compute_uv=False)[0]
    return dict(P=np.exp(r.x[0]),e=r.x[1],phase=r.x[2],a=a,pi=p[2],loss=np.sum(r.fun**2),pred=A@p,ok=r.success)
def trial_periods(X,u,t,y,lo=2.,hi=5000.):
    span=np.ptp(t)*365.25
    fs=np.linspace(1/hi,1/lo,int(span*7/lo)+1)
    scores=[]
    for ff in np.array_split(fs,int(len(fs)/350)+1):
        ph=2*np.pi*365.25*ff[:,None]*t[None,:]
        A=np.concatenate([np.broadcast_to(X,(len(ff),*X.shape)),np.cos(ph)[:,:,None]*u,np.sin(ph)[:,:,None]*u],axis=2)
        q=np.linalg.qr(A,mode='reduced')[0]
        scores.extend(np.sum(np.einsum('bni,n->bi',q,y)**2,axis=1))
    s=np.asarray(scores)
    peaks=np.unique(np.r_[0,find_peaks(s)[0],len(fs)-1])
    good=[]
    for i in peaks[np.argsort(-s[peaks])]:
        if all(abs(fs[i]-fs[k])*span>0.65 for k in good):good.append(i)
        if len(good)==6: break
    return [(1/fs[i],max(1/hi,fs[i]-.55/span),min(1/lo,fs[i]+.55/span)) for i in good]
def analyze(d,r,z):
    X,u,t=design(d)
    if abs(z)>=4:X=np.column_stack([X,d.template])
    sig=d.sigma.values
    X=X/sig[:,None];u=u/sig[:,None];y=d.ast_obs.values/sig
    valid=np.ones(len(d),bool)
    jerk=np.column_stack([X,u*t[:,None]**2,u*t[:,None]**3])
    acc=jerk[:,:-2]
    def bic(A):
        return np.sum((y-A@solve(A,y,valid))**2)+np.log(len(t))*A.shape[1]
    seeds=trial_periods(X,u,t,y)
    fits=[fit(p,e,ph,X,u,t,y,valid,1/fh,1/fl) for p,fl,fh in seeds for e,ph in ((.08,0),(.48,2),(.52,4))]
    best=min(fits,key=lambda r:r['loss'])
    ref=min([fit(r.period,r.eccentricity,ph,X,u,t,y,valid,.75*r.period,1.25*r.period) for ph in range(6)],key=lambda x:x['loss'])
    P=best['P']
    bc=best['loss']+(X.shape[1]+7)*np.log(len(t))
    par=best['pi']+(r.parallax_corrected_mas-r.parallax)
    fm=(best['a']/par)**3*(365.25/P)**2 if par>0 else np.nan
    # Five contiguous blocks of whole visits. This diagnoses sensitivity conditional on the selected mode.
    group=np.cumsum(np.r_[True,np.diff(t)*365.25>0.3])
    periods=[];ls=[];ms=[]
    for h in np.array_split(np.unique(group),5):
        test=np.isin(group,h)
        bn=min([X,acc,jerk],key=lambda A:np.sum((y-A@solve(A,y,~test))[~test]**2)+np.log(sum(~test))*A.shape[1])
        f=fit(P,best['e'],best['phase'],X,u,t,y,~test,.55*P,1.8*P)
        periods.append(f['P'])
        if f['pi']+r.parallax_corrected_mas-r.parallax>0:
            ms.append(float(mass((f['a']/(f['pi']+r.parallax_corrected_mas-r.parallax))**3*(365.25/f['P'])**2,.6)))
        ls.append([np.sum((y-f['pred'])[test]**2),np.sum((y-bn@solve(bn,y,~test))[test]**2)])
    q=np.array(ls)
    a=dict(source_id=r.source_id,n=len(d),span_d=np.ptp(t)*365.25,cycles=np.ptp(t)*365.25/P,oo_P=r.period,blind_P=P,
           dP_pct=100*(P/r.period-1),a=best['a'],pi_corr=par,e=best['e'],dark_m60=mass(fm,.6).item(),chi2=best['loss'],success=best['ok'],
           dbic5=bic(X)-bc,dbic7=bic(acc)-bc,dbic9=bic(jerk)-bc,dbic_min=min(map(bic,[X,acc,jerk]))-bc,
           local_P=ref['P'],local_minus_blind=ref['loss']-best['loss'],wins=int(sum(q[:,0]<q[:,1])),gain=1-q[:,0].sum()/q[:,1].sum(),
           p_min=min(periods),p_max=max(periods),m_min=min(ms,default=np.nan),m_max=max(ms,default=np.nan))
    d=d.copy()
    d['blind_al']=best['pred']*sig;d['jerk_al']=(jerk@solve(jerk,y,valid))*sig
    d['base5_al']=(X@solve(X,y,valid))*sig
    return a,d
def run(out):
    x=pd.read_csv(out/'epochs.csv.gz');screen=pd.read_csv(out/'screen.csv')
    logs=pd.read_csv(out/'epochs_log.csv').set_index('source_id')
    rows=[];fits=[]
    for r in screen.itertuples():
        d=x[x.source_id==r.source_id]
        if len(d)<24:continue
        data,model=analyze(d,r,logs.loc[r.source_id,'z'])
        rows.append(data);fits.append(model)
        print(r.source_id,len(d),*[round(data[k],3) for k in ('blind_P','oo_P','e','dark_m60','dbic_min','wins','gain')],flush=True)
    pd.DataFrame(rows).to_csv(out/'refits.csv',index=False)
    pd.concat(fits).to_csv(out/'predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=Path('data'))
    run(**vars(p.parse_args()))
