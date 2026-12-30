"""Test where variations originate in the single K2 field.

Measure difference amplitudes in absolute pixels and validate the
instrumental projection by re-inserting signals before estimating sky,
positions in the space of pixel shapes and the matching weights. PRF
calibration and its approximate centre remain fixed in these tests.
"""
from us_dip import *
from scipy.ndimage import uniform_filter1d
from scipy.interpolate import BSpline
from scipy.optimize import minimize_scalar
PRD=12.2019
def periodic(t,p,phase=0.):
    a=2.*np.pi*(t/p+phase)
    return np.c_[np.cos(a),np.sin(a)]
def good(s):
    return (s.neff>2.)&(s.q['cost']<4.)&(s.total>8.e4)&(s.total<1.8e5)
def detrend(t,z,step=1.4):
    knots=np.arange(t.min()-step,t.max()+step*2,step)
    X=BSpline.design_matrix(t,np.r_[[knots[0]]*3,knots,[knots[-1]]*3],3).toarray()
    return z-X@np.linalg.lstsq(X,z,rcond=1.e-8)[0]
def probe(t,y,label,pow=True):
    finite=np.isfinite(y+t);t=t[finite];y=y[finite]
    # Reject only gross positive spikes for the comparison of clocks.
    x0=np.clip(y,med(y)-7.*mad(y),med(y)+7.*mad(y))
    w=detrend(t,x0,step=1.2)
    w=np.clip(w,-6.*mad(w),6.*mad(w))
    ans=[]
    for k,X,a,b,p in [('slow',x0,4.,25.,12.2019),('fast',w,.20,1.2,.534)]:
        D=LombScargle(t,X)
        f=np.linspace(1./b,1./a,int(16.*np.ptp(t)*(1./a-1./b))+1)
        z=D.power(f);i=np.argmax(z)
        nb=(abs(1./f-p)<p*.019)
        jj=np.argmax(np.where(nb,z,-1.))
        for j,tag in [(i,'peak'),(jj,'near'),(0,'fixed')]:
            P=1./f[j]if tag!='fixed'else p
            hs=np.c_[np.ones(len(t)),periodic(t,P)]
            co=np.linalg.lstsq(hs,X,rcond=None)[0]
            ans.append(dict(label=label,test=k,what=tag,P=P,power=D.power(1./P),amp=np.linalg.norm(co[1:]),
                 n=len(t),sd=mad(X),total=med(y),c=co[1],s=co[2]))
    return ans
def compare():
    results=[]
    with np.load(K/'apertures.npz')as q:
        for key in ('tess','Alc','Blc'):
            use=q[key+'q']==0
            for lab in ('sap','pdc'):
                results.extend(probe(q[key+'t'][use],q[key+lab][use],key+lab))
    for code in ['core','focus','null6','deep','shield','indep','rich','extended']:
        with np.load(TEMP/f'curve_{code}.npz')as q:
            use=q['q']
            for lab in ['total','core','psf']:
                results.extend(probe(q['t'][use],q[lab][use],code+'_'+lab))
    for r in results:
        if r['what']=='peak'and r['label']in ['tesspdc','Alcpdc','Blcpdc','null6_core','null6_total']:
            print(r['label'],r['test'],r['P'],r['power'],r['amp'],flush=True)
    save(SP/'rotation.csv',results)

def locate(s,p,slow=True):
    t=s.t;ok=good(s);ph=periodic(t,p)
    y=s.raw
    # Time modulation of each absolute pixel after subtraction at
    # matched pointing. The reference images contain the signal too.
    x=ph-s.W@ph
    y0=y-s.W@y
    if not slow:
        X=detrend(t[ok],np.c_[x,y0[...]][ok])
        x=X[:,:2];y0=X[:,2:]
    else:
        x=x[ok];y0=y0[ok]
    coef=np.linalg.lstsq(x,y0,rcond=None)[0]
    u=coef[:,s.ap].sum(1)
    signal=u@coef/np.linalg.norm(u)
    xp=s.d['x'];yp=s.d['y'];j=np.argmax(signal)
    R=s.q['c'][:,2:4]
    # Effective modulated unit image of a star at each candidate, for
    # this actual set of pointing offsets and temporal weights.
    def image(psf):
        z=ph@(u/np.linalg.norm(u))
        H=psf*z[:,None];H=(H-s.W@H)[ok]
        if not slow:H=detrend(t[ok],H)
        return u@np.linalg.lstsq(x,H,rcond=None)[0]/np.linalg.norm(u)
    P=image(s.PrA);Q=image(s.PrB)
    M=np.c_[P,Q,np.ones(len(P)),xp-5.,yp-5.]
    c=np.linalg.lstsq(M,signal,rcond=None)[0]
    rms=lambda ix:np.linalg.norm(signal-M[:,ix]@np.linalg.lstsq(M[:,ix],signal,rcond=None)[0])
    cent=lambda v:(v[s.ap]@np.stack([xp[s.ap],yp[s.ap]]).T/v[s.ap].sum())
    rr=cent(signal);a=cent(P);b=cent(Q)
    useA=s.q['c'][ok,2:4].mean(0)
    amp=signal[s.ap].sum()
    info=dict(mode=s.mode,period=p,n=ok.sum(),pcol=xp[j],prow=yp[j],amp=amp,X=rr[0],Y=rr[1],
            xA=a[0],yA=a[1],xB=b[0],yB=b[1],distA=np.linalg.norm(rr-a),distB=np.linalg.norm(rr-b),
            A=c[0],B=c[1],errA=rms([0,2,3,4]),errB=rms([1,2,3,4]),errBoth=rms([0,1,2,3,4]))
    pix=[dict(mode=s.mode,period=p,col=i,row=j,signal=r,A=q,B=d,c=x,s=y)for i,j,r,q,d,x,y in zip(xp,yp,signal,P,Q,*coef)]
    return info,pix

def vals(s):
    out={}
    for name in ('core','psf','bright'):
        R,_=s.operator(name)
        out[name]=s.test(R,s.r0)
    out['total']=s.total
    return out
def injected(s,key,rng):
    n=len(s.t);w=rng.random(n);U=np.zeros(n)
    if key in ('slow','fast'):
        x=periodic(s.t,PRD if key=='slow'else .534)
        U=x@np.array([.2,-np.sqrt(.96)])
    elif key=='white':U=rng.normal(size=n);U=np.clip(U,-2.,2.)
    elif key=='dips':
        for tt in s.t[0]+np.arange(.53,np.ptp(s.t),1.16943):
            U[abs(s.t-tt)<.040]=-1.
    elif key=='blips':
        for tt in s.t[0]+np.arange(.16,np.ptp(s.t),.53981):
            U[abs(s.t-tt)<.023]=-1.
    elif key=='rare':
        for tt in s.t[0]+np.arange(.83,np.ptp(s.t),5.762):
            U[abs(s.t-tt)<.076]=-1.
    return U
def run(mode,check=True):
    s=Visit(mode);u=good(s);x=vals(s);rng=np.random.default_rng(92803)
    a=[];z=[]
    for p in [PRD,.534,.533]:
        r,m=locate(s,p,p>2.);a.append(r);z.extend(m)
    save(SP/f'map_{mode}.csv',a);save(SP/f'pimage_{mode}.csv',z)
    if not check:return
    data=[]
    for probe in ('white','dips','rare','blips','slow','fast'):
        y=injected(s,probe,rng)
        for body,scale,V in [('B',45.,s.PrB),('A',45.,s.modelA),('A',3000.,s.modelA),('control',45.,s.PrA)]:
            if probe in ('blips','rare')and body=='control':continue
            # Re-estimate sky, motion coordinates, temporal weights and
            # flux projection after changing the actual source pixels.
            q=Visit(mode,scale*y[:,None]*V)
            v=vals(q)
            for lab in v:
                yy=v[lab]-x[lab];r=yy[u]
                f=y[u]-med(y[u]);ff=f-f.mean()
                val=(r@ff)/(ff@ff)/scale
                w=med(yy[u&(y<-.5)])-med(yy[u&(y>=0.)])
                data.append(dict(mode=mode,test=probe,body=body,scale=scale,channel=lab,n=u.sum(),used=(u&(y<-.5)).sum(),
                    response=val,amp=-w/scale,sd=mad(r-scale*val*f)/scale,keep=(u&good(q)).sum()/u.sum()))
    save(SP/f'cal_{mode}.csv',data)
    print(mode,a[0],flush=True)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));code=sys.argv[1].split(',')[i]
    if code=='compare':compare()
    else:run(code,len(sys.argv)==2)
