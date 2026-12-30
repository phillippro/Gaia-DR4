"""Order-level, cross-season, negative-control and matched-BERV consistency tests.
Use each night exactly once. The spectral segments are not independent orbital epochs.
"""
from disjoint import D,save
import csv
import numpy as np
from scipy.optimize import linear_sum_assignment
def read(name):return list(csv.DictReader(open(D/(name+'.csv'))))
d=read('crires_headers')
day=np.array([r['date'] for r in d]);T=np.array([float(r['bjd_tdb']) for r in d])
s=np.where(T<2460500,1,np.where(T<2460900,2,3))
valid=np.array([float(r['pix_snr'])>=6 for r in d])
common=valid&np.array([r['published']=='True' for r in d])
pub,yp,ep=np.loadtxt(D/'published.dat').T
b=np.array([float(r['bary_kms']) for r in d])
air=np.array([float(r['airmass']) for r in d])
rv=np.array([float(r['signal'] or 'nan') for r in d])
assert common.sum()==21 and np.allclose(rv[common],yp[:21])
assert np.all(np.abs(T[common]-pub[:21])<.005)
def reduce(q,max_se=.7,allowed=range(21),independent=False):
    # Robustly combine one order x chip grid at each epoch. Keep the zero point
    # for each external template separate. No velocity from the paper is a weight.
    w=np.zeros((23,21));y=np.zeros_like(w)
    for r in q:
        i,h=int(r['index']),int(r['h'])
        if h not in allowed or not valid[i]:continue
        if independent and s[i]==3 and int(r['template'])!=1:continue
        e,c,a=[float(r[x]) for x in ['shift_err','cal_se','amp']]
        if not (.35<a<1.8 and c<max_se and e<2.):continue
        assert not w[i,h]
        w[i,h]=1./(e**2+(.55*c)**2)
        y[i,h]=float(r['shift'])
    out=np.zeros((23,4))*np.nan
    for j in ([1,2] if independent else [0]):
        mask=(s==1 if j==1 else s>1) if j else (s>=1)
        g=w[mask];r=y[mask]
        theta=np.zeros((len(g),1));bias=np.zeros(21)
        for k in range(12):
            p=g/(1.+g*(r-theta-bias)**2/9.)
            theta=((p*(r-bias)).sum(1)/np.maximum(p.sum(1),1.e-9))[:,None]
            bias=(p*(r-theta)).sum(0)/np.maximum(p.sum(0),1.e-9)
            bias-=np.average(bias,weights=p.sum(0))
        n=(g>0).sum(1)
        c2=(p*(r-theta-bias)**2).sum(1)/np.maximum(1.,n-1.)
        se=np.sqrt(np.maximum(1.,c2)/np.maximum(1.e-8,p.sum(1)))
        out[mask]=np.c_[theta[:,0]*1000,se*1000,n,c2]
    out[out[:,2]<min(3,max(1,len(allowed)//2)),:2]=np.nan
    return out
def regress(y,w,X):
    q=np.linalg.lstsq(w[:,None]*X,w*y,rcond=1.e-10)[0]
    r=y-X@q
    return q,np.sum((r*w)**2),r
def gls(t,y,e,N,ref=171.39):
    w=1./e
    beta,chi,z=regress(y,w,N)
    q=2*np.pi*(t-2460230.)
    f=np.linspace(.00125,.1,4801)
    aa=np.stack([np.cos(f[:,None]*q),np.sin(f[:,None]*q)],axis=-1)
    U=np.linalg.qr(N*w[:,None])[0]
    A=aa*w[None,:,None];A=A-U@(U.T@A)
    R=np.einsum('ijk,j->ik',A,z*w)
    result=np.einsum('ij,ij->i',R,np.linalg.solve(A.transpose(0,2,1)@A,R[...,None])[...,0])
    a=np.argmax(result);ph=q/ref
    M=np.column_stack([N,np.cos(ph),np.sin(ph)])
    v,alt,r=regress(y,w,M)
    V=np.linalg.inv((M*w[:,None]).T@(M*w[:,None]))[-2:,-2:]
    k=np.linalg.norm(v[-2:]);u=v[-2:]/max(k,1.e-12)
    return dict(power=result[a]/chi,best=1/f[a],K171=k,Kformal=np.sqrt(u@V@u),phase_days=(np.arctan2(*v[-2:][::-1])%(2*np.pi))*ref/(2*np.pi),
        ph_error=ref/(2*np.pi)*np.sqrt(np.trace(V)-u@V@u)/max(k,1.e-12),chi0=chi,gain171=chi-alt,alt_chi=alt,rms=np.mean(r*r)**.5)
def indices():
    q=read('cd_calibrated');a=[]
    for i in range(len(d)):
        good=[r for r in q if int(r['source'])==i and float(r['shift_se'])<.7]
        a.append([np.median([float(r[f]) for r in good]) if good else np.nan for f in ['scale_water','shift','width','resid','snr','slope']])
    return np.array(a)
def run():
    out=[];series=[];nights=[];pairs=[]
    primary=read('cd_final_segments')
    ext=read('disjoint')
    av=indices();ctrl=np.column_stack([b,air,av]);keys=['BERV','airmass','water','wave_shift','width','line_rms','snr','wave_slope']
    std=(ctrl-np.nanmedian(ctrl[common],axis=0))/np.nanstd(ctrl[common],axis=0)
    assert np.isfinite(std[valid]).all()
    for i,r in enumerate(d):
        nights.append(dict(index=i,date=day[i],bjd=T[i],season=s[i],valid=int(valid[i]),published=int(common[i]),**dict(zip(keys,ctrl[i]))))
    specs=[('refined',primary,False)]+[('external'+str(k),[r for r in ext if float(r['trans'])==k],True) for k in (.90,.97,.78)]
    for name,q,indep in specs:
        subsets=[('full',range(21)),('blue',range(9)),('red',range(9,21))]
        for j in range(3):subsets+=[('det'+str(j+1),range(j,21,3)),('omit_det'+str(j+1),[k for k in range(21) if k%3!=j])]
        for j in range(7):subsets+=[('ord'+str(j+2),range(j*3,j*3+3)),('omit_ord'+str(j+2),[k for k in range(21) if k//3!=j])]
        for tag,h in subsets:
            allv=reduce(q,.7,h,indep)
            y,e,cnt,chi=allv.T
            mask=common&np.isfinite(y+e)
            if mask.sum()<13:continue
            if tag=='full':
                for i in np.flatnonzero(valid):
                    series.append(dict(series=name,date=day[i],index=i,y=y[i],err=e[i],n=int(cnt[i]),chi=chi[i],t=T[i],season=s[i],template=(2 if s[i]==1 else 1) if indep else 0))
                ii=np.flatnonzero(common&(s==1));jj=np.flatnonzero(common&(s==2))
                dif=abs(b[ii,None]-b[jj])
                # Maximum-cardinality matching below 1.5 km/s, then minimum absolute BERV difference.
                k,l=linear_sum_assignment(dif+100.*(dif>1.5))
                for i,j in zip(ii[k],jj[l]):
                    if abs(b[i]-b[j])>1.5:continue
                    pairs.append(dict(series=name,early=day[i],late=day[j],separation=T[j]-T[i],dBERV=b[j]-b[i],
                        published_diff=rv[j]-rv[i],delta=y[j]-y[i],sigma=np.sqrt(e[i]**2+e[j]**2+2*60.**2)))
            settings=['offset','berv','atmosphere'] if tag=='full' else ['offset']
            for check in settings:
                for sel in (['all','season1','season2'] if tag=='full' and check=='offset' else ['all']):
                    validi=mask&(s==int(sel[-1])) if sel!='all' else mask
                    ns=[np.ones(len(s))]
                    if indep and sel=='all':ns.append((s==1).astype(float))
                    if check!='offset':ns.append(std[:,0])
                    if check=='atmosphere':ns+=list(std[:,1:4].T)
                    N=np.array(ns).T[validi]
                    a=y[validi];w=1./np.hypot(e[validi],60.)
                    p=gls(T[validi],a,1./w,N)
                    yp=rv[validi];fit,v,res=regress(a,w,np.c_[N,yp])
                    u=regress(a,w,N)[2];v=regress(yp,w,N)[2]
                    row=dict(series=name,subset=tag,check=check,epochs=sel,n=len(a),nseg=int(cnt[validi].sum()),slope=fit[-1],r=np.corrcoef(u,v)[0,1],
                        rms_against_published=np.sqrt(np.mean(regress(a-yp,w,N)[2]**2)),**p)
                    out.append(row)
    # Negative controls are indices measured contemporaneously. Units are standardized.
    controls=[]
    for j,key in enumerate(keys):
        v=std[common,j]
        if np.ptp(v)<1.e-6:continue
        controls.append(dict(name=key,r=np.corrcoef(v,rv[common])[0,1],**gls(T[common],v,np.ones(len(v)),np.ones((len(v),1)))))
    for file,rows in [('chip_fits',out),('epochs',nights),('controls',controls),('velocities',series),('matched',pairs)]:
        save(file+'.csv',rows)
    print(len(out),'order and detector fits',len(series),'velocities',len(pairs),'paired differences')
if __name__=='__main__':run()

