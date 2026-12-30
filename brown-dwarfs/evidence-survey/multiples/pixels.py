"""Conditional spectral increments. Systemic RV and spectral line depth are nuisance variables.
Results are contingent on a template, diagonal flux errors and the recorded masks.
"""
import sys,ctypes as ct
from functools import lru_cache
from scipy.special import log_ndtr,logsumexp
from scipy.integrate import quad
from projected import *
from verify import epoch,trial,nodes,qmc,norm
S=['gj406_data','vb10_data','gl752_data','gj406_flat','gj406_middle']
SETS=['full','clear','deblend','warm','narrow','broad','coherent']
GAM=(-64.,48.)
@lru_cache(None)
def kernel():
    k=ct.CDLL(os.environ.get('BD_SHIFT',str(R.parent/'lib'/'shift.so'))).shift
    k.argtypes=[ct.c_int]*6+[ct.c_void_p]*3;k.restype=ct.c_int
    return k
def avg(x,axis=0):
    return logsumexp(x,axis=axis)-np.log(x.shape[axis])
def ll(xy,xx,w=1.5):
    d=xx+w**-2
    z=xy/np.sqrt(d)
    return -.5*np.log(d)-np.log(w)+.5*z*z+np.log(2.)+log_ndtr(z)
def integrate(z):
    p=np.copy(z);p[...,(0,-1)]-=np.log(2.)
    return logsumexp(p,axis=-1)-np.log(z.shape[-1]-1)
class Obs:
    def __init__(self,c,template='gj406_data',pick='full',dg=.5):
        with np.load(R/'spec'/('grid_'+c+'_'+template+'.npz')) as z:
            self.t=z['t'];self.g=z['grid']
            self.mask=(z['deblended_ccds']==0 if pick=='clear' else z['deblended_ccds']>0 if pick=='deblend'
                       else np.ones(len(self.t),bool))
            self.sig=np.ascontiguousarray(np.stack((z['xy'],z['xx']),axis=1)[self.mask])
            if pick=='warm':self.sig/=(1.5**2)
            self.s=3. if pick=='broad' else .5 if pick=='narrow' else 1.5
            self.gamma=np.arange(GAM[0],GAM[1]+.01,dg);self.dg=dg
            self.n=self.mask.sum()
            self.rows=[(a,z['v'+a['k']]) for a in read(R/'tracks.csv') if a['star']==c]
            self.zero=self.scores(np.zeros(len(self.t)))
            self.log0=integrate(self.zero)[0]
            self.meta=dict(star=c,template=template,subset=pick,n=self.n,g0=self.gamma[self.zero[0].argmax()],log0=self.log0)
    def cross(self,v):
        v=np.ascontiguousarray(np.atleast_2d(v)[:,self.mask],dtype=float)
        ng=len(self.gamma)
        x=np.empty((len(v),2,ng))
        err=kernel()(int(self.n),len(self.g),ng,int(4*self.dg),int((GAM[0]-self.g[0])*4),
                     len(v),self.sig.ctypes.data,v.ctypes.data,x.ctypes.data)
        if err:raise ValueError([err,np.min(v),np.max(v)])
        return x[:,0],x[:,1]
    def scores(self,v):
        return ll(*self.cross(v),self.s)
    def inc(self,v):
        return integrate(self.scores(v))-self.log0
    def check(self):
        # Compare the native kernel with independent splines and quadrature.
        from scipy.interpolate import CubicSpline
        z=self.rows[-1][1];a,b=self.cross(z)
        cs=CubicSpline(self.g,self.sig,axis=-1)
        xp=np.sum([cs(self.gamma+u)[i] for i,u in enumerate(z[self.mask])],axis=0)
        i=self.zero[0].argmax();x,y=a[0,i],b[0,i]
        c=ll(x,y,self.s)
        test=quad(lambda h:np.exp(x*h-.5*h*h*(y+self.s**-2)-c)*np.sqrt(2/np.pi)/self.s,0,10.,
                  points=[max(.0001,x/(y+self.s**-2))],epsabs=1e-11,epsrel=1e-11)[0]
        return max(abs(xp[0]-a[0]).max(),abs(xp[1]-b[0]).max()),abs(test-1.)
def baseline():
    rows=[];checks=[]
    for c in 'ABT':
        for tpl in S[:3 if c=='T' else 5]:
            opts=SETS[:1] if c=='T' else SETS[:-1]
            for pick in opts:
                a=Obs(c,tpl,pick);b=Obs(c,tpl,pick,.25)
                if not a.n:continue
                if pick=='full':
                    spline,q=a.check()
                    checks.append(dict(**a.meta,interp=spline,quad=q))
                    assert q<1.e-9 and spline<(.0003 if c=='T' else .00001)
                for t,v in a.rows:
                    z=np.stack([v,-v])
                    p,h=a.inc(z),b.inc(z)
                    rows.append(dict(**a.meta,track=t['name'],p=t['P'],K=t['K'],plus=p[0],minus=p[1],
                                     lnmean=avg(p),pplus=np.exp(p[0]-logsumexp(p)),max_step=max(abs(p-h))))
    save(R/'pixel_check.csv',checks);save(R/'pixel_tracks.csv',rows)
    print(len(rows),'grid tolerance',max(q['max_step'] for q in rows),flush=True)
if __name__=='__main__' and len(sys.argv)==1:baseline()

def draws(j,rep,n,tA,tB,tag='full'):
    m=Fit('j1633',tag,j)
    path=OUT/f'orbit_j1633_{tag}_{j}_{rep}.npz'
    z=qmc.Sobol(8,scramble=True,seed=819030+79*j+rep).random_base2(n)
    with np.load(path) as f:
        ix=np.searchsorted(f['w'].cumsum(),z[:,0])
        x=f['x'][ix];ell=f['ll'][ix]
    a=np.array([m.result(k)[1] for k in x]);assert max(abs(a[:,19]-ell))<1.e-6
    p=np.zeros((len(x),32));p[:,m.idx]=x
    y=a[:,30:35]+np.einsum('ijk,ik->ij',a[:,35:].reshape(-1,5,5),norm.ppf(z[:,1:6]))
    # Consistent labels per draw, accounting for changes in the dominant axis.
    h=nodes(y)
    h[(h*a[:,17:19]).sum(1)<0]*=-1
    scale=1+.9*z[:,6]
    P,T,e=p[:,2:5].T[:,:,None]
    d=epoch(tA[None],P,e,-TAU*T/P)[1]
    ref=np.sum(d*h.T[...,None],axis=0)
    def extra(k,t):
        if k not in m.tail:return np.zeros((len(x),len(t)))
        sl=slice(16+8*k,23+8*k)
        p0,e0,w,c,O,o,q=p[:,sl].T[...,None]
        b=(p[:,5+k,None]*(1+q)*(p0/Y)**2)**(1./3.)
        u,v=epoch(t[None],p0,e0,w)[1]
        vv=b*q/(1+q)*np.sqrt(1.-c*c)*(np.sin(o)*u+np.cos(o)*v)
        for i in range(0,len(x),max(1,len(x)//25)):
            assert max(abs(vv[i]-trial(t,k,p[i])[2]))<1.e-8
        return vv
    va,vb=extra(0,tA),extra(1,tB)
    # A luminous companion to B can dilute a Doppler signal in unresolved light.
    # The diluted prediction is only a line-centroid sensitivity approximation.
    fb=p[:,30];eta=p[:,13]
    bright=(fb**eta)/(1+fb**eta) if j==4 else np.zeros(len(z))
    dilution=1.-bright*(1.+fb)/np.maximum(fb,1e-15)
    if j==4:vb*=dilution[:,None]
    return ref,va,vb,scale,p,a
def linked(a,b,x,y,delta=3.5):
    """Sensitivity: uniform differential zero point within the approximate wide escape speed.
    Same ratio convention as independent offsets. Normalize by the constant-RV prediction."""
    ng=len(a.gamma);w=np.ones(ng);w[[0,-1]]=.5
    i=np.arange(ng);rangeg=delta/a.dg
    mat=np.clip(rangeg+.5-abs(i[:,None]-i[None,:]),0,1)*w[None,:]*w[:,None]
    def binlik(U,V):
        m=U.max(1);n=V.max(1)
        return np.log(((np.exp(U-m[:,None])@mat)*np.exp(V-n[:,None])).sum(1))+m+n
    return binlik(x,y)-binlik(a.zero,b.zero)
def stats(t,w):
    W=np.exp(w-logsumexp(w))
    return float(W@t)
def posterior(j,rep,n,label,tag='full'):
    a=Obs('A');b=Obs('B')
    ref,va,vb,scale,p,s=draws(j,rep,n,a.t,b.t,tag)
    use=[(S[0],'full'),(S[1],'full'),(S[2],'full'),(S[0],'clear'),(S[0],'deblend'),(S[0],'warm'),
          (S[3],'full'),(S[4],'full'),(S[0],'narrow'),(S[0],'broad')]
    if label=='test':use=use[:1]
    if label=='second':use=use[3:]
    if label=='main':use=use[:3]
    rows=[]
    for tpl,pick in use:
        a=Obs('A',tpl,pick);b=Obs('B',tpl,pick)
        vv=[('primary',scale)]
        if tpl==S[0] and pick=='full':vv+=[('light',np.ones(len(scale)))]
        u=b.scores(vb);bl=integrate(u)-b.log0
        for layer,c in vv:
            w=ref*c[:,None]
            y=np.stack([a.scores(va+w),a.scores(va-w)])
            z=integrate(y)-a.log0;al=avg(z)
            for link,like in [('free',al+bl)]+([('linked',avg(np.stack([linked(a,b,h,u) for h in y])))]
                                    if pick=='full' and layer=='primary' and tpl in S[:3] else []):
                u0=like[:len(like)//2];u1=like[len(like)//2:]
                row=dict(template=tpl,subset=pick,layer=layer,offset=link,model=j,rep=rep,tag=tag,n=len(like),
                   A=avg(al),B=avg(bl),joint=avg(like),split=abs(avg(u1)-avg(u0)),
                   nESS=np.exp(2*logsumexp(like)-logsumexp(2*like)),
                   piPlus=np.exp(avg(z[0])-avg(al))/2,prior_s=np.mean(c),post_s=stats(c,like),
                   mBini=np.mean(s[:,9]),mBpost=stats(s[:,9],like),p32ini=np.mean(abs(p[:,24]-32.)<.5),
                   p32post=stats(abs(p[:,24]-32.)<.5,like))
                rows.append(row)
                print(tpl,pick,layer,link,round(row['joint'],4),round(row['split'],4),round(row['nESS']),flush=True)
    save(R/f'pix_{tag}_{label}_{j}_{rep}.csv',rows)
if __name__=='__main__' and len(sys.argv)>1:
    tag,label,i,n=sys.argv[1:]
    posterior(int(i)%6,int(i)//6,int(n),label,tag)
