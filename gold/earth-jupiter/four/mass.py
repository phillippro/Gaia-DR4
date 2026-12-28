"""Physical mass classifications in each arm, conditional on fixed CLS ephemerides.
No Hipparcos likelihood in G/GR. No RV likelihood in G/HG.
"""
from injections import *
from scipy.stats import qmc
from scipy.special import logsumexp
import pandas as pd

def classify(x,mode,seed):
    withrv=mode in ('GR','HGR')
    hip=mode in ('HG','HGR')
    if hip:err,q,y=x.err,x.qa,x.ya
    else:err,q,_,y=gaia(x)
    n=len(x.planets)
    A=resid(q,np.column_stack([s.A[:len(y)] for s in x.planets])/err[:,None])
    v=resid(x.qr,np.column_stack([s.u for s in x.planets])/x.er[:,None])
    # Independent isotropic poles. Analytically integrate linear reflex
    # semimajor axes (flat prior in au for each, positive draws retained).
    aa=A.T@A;ay=A.T@y;vv=v.T@v;vy=v.T@x.yrv
    rng=np.random.default_rng(seed)
    u=qmc.Sobol(2*n,scramble=True,seed=seed).random_base2(16 if n==1 else 19)
    B=[];V=[];H=[];b=[]
    for j,s in enumerate(x.planets):
        ci=2*u[:,j*2]-1;om=2*np.pi*u[:,j*2+1]
        a=x.pl*np.c_[np.cos(om),np.sin(om),-ci*np.sin(om),ci*np.cos(om)]
        k=2*np.pi*md.AU/s.orb[0]*np.sqrt((1-ci**2)/(1-s.orb[1]**2))*int(withrv)
        i=slice(4*j,4*j+4);B.append(a);V.append(k)
        H.append(np.sum((a@aa[i,i])*a,axis=1)+k*k*vv[j,j])
        b.append(a@ay[i]+k*vy[j])
    if n==1:
        det=H[0];mu=[b[0]/det];sd=[det**-.5]
    else:
        cross=np.sum((B[0]@aa[:4,4:])*B[1],axis=1)+V[0]*V[1]*vv[0,1]
        det=H[0]*H[1]-cross**2
        mu=[(H[1]*b[0]-cross*b[1])/det,(H[0]*b[1]-cross*b[0])/det]
        sd=[np.sqrt(H[1]/det),np.sqrt(H[0]/det)]
        rho=-cross/np.sqrt(H[0]*H[1])
    logw=.5*(sum(bb*mm for bb,mm in zip(b,mu))-np.log(det))
    w=np.exp(logw-logsumexp(logw))
    idx=rng.choice(len(w),size=32768,p=w/w.sum())
    z=rng.normal(size=(n,len(idx)))
    if n==2:z[1]=rho[idx]*z[0]+np.sqrt(1-rho[idx]**2)*z[1]
    a=np.array([mu[j][idx]+z[j]*sd[j][idx] for j in range(n)])
    good=(a>0).all(axis=0)
    assert good.sum()>=100
    mass=np.zeros_like(a[:,good])
    periods=np.array([p.orb[0] for p in x.planets])[:,None]
    for _ in range(14):mass=a[:,good]*((x.M+mass)/periods)**(2/3)
    mass*=md.mj
    # Catalogue radii define sides of 4 au in this controlled comparison.
    # The external floating-orbit sensitivity run instead uses joint classifications.
    rows=[];states=[]
    for j,p in enumerate(x.planets):
        s=mass[j]
        category=np.where((p.a<4)&(s>=.1)&(s<13),1,np.where((p.a>=4)&(s>=.3)&(s<3),2,0))
        states.append(category)
        rows.append([x.name,mode,p.j,p.a,p.period,*np.quantile(s,[.16,.5,.84]),
                     (category==1).mean(),(category==2).mean(),1/(w@w)])
    hist=[]
    for mask in range(1<<n):
        cls=np.bitwise_or.reduce([a*int(mask>>j&1) for j,a in enumerate(states)],axis=0)
        hist.append([x.name,mode,mask,*(np.bincount(cls,minlength=4)/len(cls))])
    return rows,hist
def work(name):
    x=md.observations(name)
    return [classify(x,mode,196+int(x.row.hip)) for mode in arms]
if __name__=='__main__':
    a=[];h=[]
    win=pd.read_csv('results/windows.csv',dtype={'name':str})
    with get_context('spawn').Pool(3,initializer=init) as pool:
        for out in pool.imap(work,win.loc[win.cat>0,'name']):
            for r,s in out:a.extend(r);h.extend(s)
    pd.DataFrame(a,columns='name arm j axis_CLS period_CLS m16 m50 m84 pA pB ess'.split()).to_csv('four/results/mass.csv',index=False)
    pd.DataFrame(h,columns='name arm matchmask none A B AB'.split()).to_csv('four/results/label.csv',index=False)
