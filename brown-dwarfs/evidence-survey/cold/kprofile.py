"""Profile likelihood for a Doppler broadening kernel, using detector pixels.

A kernel is common only within an epoch. We retain equations per exposure
and echelle order, permitting held-out predictions and alternative templates.
Line amplitudes are nuisance parameters. Noise here describes the pixel
model and cannot measure the systematic floor of two real nights.
"""
from kbatch import *
from scipy.optimize import minimize
from scipy.special import ndtr
from scipy.linalg import block_diag
from pathlib import Path
PRO=N/'profiles'
SUP=P.parent/'outputs'/'kprofile'
V=np.arange(-80.,81.,1.)
VELBASE={'w04B':-59.,'w12B':-30.,'w12A':-29.,'compB':56.}
EP={'w04B':'S','w12B':'NM','w12A':'NM','compB':'NM'}
TEMP={'w04B':(1900,1800),'w12B':(2200,1800),'w12A':(3300,3500),'compB':(3300,3500)}
# The native wavelength grid is finer than the instrumental width.
def profile_piece(b,r,Tset,rule,check=False):
    i=b['i'];mode=setting(i)[0]
    y=b['obs'];z=b['u'];x=b['flat'];l=b['l'].copy();B=b['disp']
    inst=3.65 if mode=='N'else 4.95
    if rule=='wider':inst=3.9 if mode=='N'else 6.25
    if rule=='small':inst=3. if mode=='N'else 3.9
    if rule not in ('blind','ind'):
        l+=B@np.array([float(r['d'+str(k)])for k in range(3)])
    # Use a fixed, independently estimated atmospheric basis, with first
    # derivatives for changes in dispersion. No stellar spectrum employed
    # in the continuum calculation.
    G=trbasis(mode)
    atm=G(l);d=G(l,1)[:,0];f=atm[:,0,None]
    X=np.c_[f*x,atm[:,1:],d[:,None]*B,d*z**3]
    reg=np.r_[[1.e-9],np.full(8,.35),np.full(6,.035),[.15,.1],1./np.array([b['width'],.68,.48,1.])**2]
    w=b['w0'].copy()
    for k in range(4):
        H=X.T*w
        a=np.linalg.solve(H@X+np.diag(reg),H@y)
        resid=y-X@a
        if k<3:
            # Fixed robust weights prevent favouring a particular line profile.
            u=resid*np.sqrt(b['w0']);s=max(1.,np.median(abs(u))/.67449)
            w=b['w0']/(1.+(u/(5.*s))**2)
    continuum=x@a[:9]
    trans=f[:,0]*np.clip(continuum,.05,3.)
    # Template errors and throughput vary strongly from order to order.
    # Refit a single positive line contrast for each epoch-order block.
    C0=VELBASE[name(i)]
    u=l+b['bc']-C0
    D=np.hstack([model(t,0.,inst)(u[:,None]-V[None,:])*trans[:,None] for t in Tset])
    # All sufficient statistics use the same nuisance projection and pixels.
    H=X.T*w;R=H@X+np.diag(reg);K=H@D
    s=D.T@(w*resid);L=(D.T*w)@D-K.T@np.linalg.solve(R,K)
    L=(L+L.T)*.5
    wss=y@(w*resid)
    if check:
        for vp,rot in [(-4.,18.),(0.,9.),(14.5,5.)]:
            W=rotation(vp,rot)[0]
            coef=np.r_[W*.7,W*.3] if len(Tset)==2 else W
            H0=np.c_[X,D@coef]
            ridge=np.diag(np.sqrt(np.r_[reg,0.]))
            aa=np.r_[np.sqrt(w)[:,None]*H0,ridge]
            yy=np.r_[np.sqrt(w)*y,np.zeros(len(reg)+1)]
            z0=np.linalg.lstsq(aa,yy,rcond=None)[0]
            score=wss-(coef@s)**2/(coef@L@coef)
            norm=(coef@s)/(coef@L@coef)
            diff=max(abs(aa@z0-yy))
            assert np.isclose((aa@z0-yy)@(aa@z0-yy),score,rtol=1.e-9)
            assert np.isclose(norm,z0[-1],rtol=1.e-7,atol=1.e-10)
    return s,L,wss,len(y)
def readlabel(k):
    return 'teststar'if k=='compB'else 'science'
def basepath(k,rule):
    return SUP/(k+'_'+rule+'.npz')
def build(k,rule):
    target=readlabel(k)
    sl,st=calibration('com_'if k=='compB'else '')
    data=sources(target)
    op=rule if rule in ('dry','loose','aperture','free','left','right')else 'main'
    rows={(int(r['i']),int(r['j'])):r for r in rd(RES/f'{target}_test_{op}.csv')if r['m']==k}
    Tset=TEMP[k]
    o=[];checked=set()
    for i,arrays in data:
        if name(i)!=k:continue
        for j in [6,7,8]:
            d=rows.get((i,j))
            if d is None:continue
            tt,rot,rv=tempstar(k)
            f,w,f2=arrays[:,j-6,:]
            b=basis(i,j,sl,st,f2 if rule=='aperture'else f,w,rv,tt,op)
            if b is None:continue
            tok=(j,setting(i))
            s,L,wss,n=profile_piece(b,d,Tset,rule,tok not in checked)
            checked.add(tok)
            o.append((i,j,s,L,wss,n,float(d['quality']),float(d['bjd'])))
        print(i,j,setting(i),len(o),flush=True)
    assert o
    SUP.mkdir(parents=True,exist_ok=True)
    np.savez(basepath(k,rule),**dict(zip('ijbRwnqt',map(np.array,zip(*o)))))
    print(k,rule,len(o),'independent solves',3*len(checked),flush=True)
# Integrated rotation probability with linear limb darkening coefficient 0.6.
# Analytic first derivatives are with respect to velocity and projected spin.
E=np.r_[V-.5,V[-1]+.5]
def rotation(c,w,normal=False):
    u=(E-c)/w
    if normal:
        x=u/.475
        F=ndtr(x);p=np.exp(-x**2*.5)/(.475*np.sqrt(2.*np.pi))
    else:
        x=np.clip(u,-1.,1.)
        q=np.sqrt(1.-x*x)
        F=(.4*(np.arcsin(x)+x*q)+.3*np.pi*x*(1.-x*x/3.))/(.8*np.pi)+.5
        p=(.8*q+.3*np.pi*(1.-x*x))/(.8*np.pi)
    return np.diff(np.stack((F,-p/w,-u*p/w)),axis=1)
def load(k,rule):
    with np.load(basepath(k,rule))as f:
        d={x:f[x]for x in f.files}
    d['night']=np.array([setting(i)[0]for i in d['i']])
    d['nod']=np.array([setting(i)[1]for i in d['i']])
    d['snr']=np.array([float(M[i]['snr']) for i in d['i']])
    return d
def active(index,k):
    return np.r_[k*len(V):(k+1)*len(V)]
class Epoch:
    def __init__(self,d,use,flav='prime',by='j'):
        pp,ss={'prime':(0,0),'cool':(1,1),'mix':(0,1),'invert':(1,0)}[flav]
        self.flav=flav;self.two=pp!=ss
        I=np.r_[active(0,pp),active(0,ss)] if pp!=ss else active(0,pp)
        groups=d['i']*10+d['j']if by=='each'else d[by]
        self.groups=np.unique(groups[use])
        self.n=len(self.groups)
        assert self.n>0
        b=[];r=[];pix=[];ssq=[]
        for g in self.groups:
            w=use&(groups==g)
            b.append(d['b'][w].sum(0)[I]);r.append(d['R'][w].sum(0)[np.ix_(I,I)])
            pix.append(d['n'][w].sum());ssq.append(d['w'][w].sum())
        self.b=np.asarray(b);self.L=np.asarray(r)
        self.npix=sum(pix);self.S=sum(ssq)
    def score(self,m,am=None,grad=False):
        # Positivity prevents fitting emission with a negative contrast.
        a=self.b@m;r=self.L@m;v=r@m
        assert (v>0.).all()
        if am is None:am=np.maximum(a/v,0.)
        gain=am@(2.*a-am*v)
        if not grad:return gain,am
        return gain,2.*am@(self.b-am[:,None]*r)
    def kernel(self,P,norm=False):
        if len(P)==2:
            return rotation(*P,norm)
        v,w,d,z,f=P
        a,b,c=rotation(v,w,norm)
        g,h,j=rotation(d,z,norm)
        if self.two:
            A=np.r_[(1.-f)*a,f*g];u=a*0.
            D=np.r_[-a,g]
            return np.stack([A,np.r_[(1.-f)*b,u],np.r_[(1.-f)*c,u],np.r_[u,f*h],np.r_[u,f*j],D])
        return np.stack([(1.-f)*a+f*g,(1.-f)*b,(1.-f)*c,f*h,f*j,g-a])
    def cost(self,P,norm=False):
        M=self.kernel(P,norm)
        y,g=self.score(M[0],grad=True)
        return -y,-M[1:]@g
    def predict(self,P,am=None,norm=False):
        M=self.kernel(P,norm)[0]
        gain,amp=self.score(M,am)
        return self.S-gain,amp
    def test(self):
        # Ensure the kernel normalization, amplitude profiling and gradients
        # are all evaluated consistently, also with two template libraries.
        y=np.array([-4.37,12.22,8.81,10.932,.435])
        for n in [False,True]:
            for p in ([y] if self.two else [y,y[:2]]):
                assert abs(self.kernel(p,n)[0].sum()-1.)<.0001
                c,g=self.cost(p,n)
                h=1.e-5
                z=np.array([(self.cost(p+a,n)[0]-self.cost(p-a,n)[0])/(2.*h)for a in np.eye(len(p))*h])
                assert np.allclose(g,z,atol=2.e-5,rtol=1.e-5),(g,z)
def select(d,ep,cut,epoch=None):
    # Use the full epoch unless a predeclared diagnostic subset is requested.
    ok=d['night']==ep
    if cut=='all':return ok
    if cut in ['strong','weak']:return ok&((d['snr']>=np.median(d['snr'][ok]))==(cut=='strong'))
    if cut in ['first','second']:
        t=np.median(np.unique(d['t'][ok]));return ok&((d['t']<t)==(cut=='first'))
    if cut in ['nodA','nodB']:return ok&(d['nod']==cut[-1])
    if cut in ['q','q15']:return ok&(d['q']>=(2.5 if cut=='q'else 15.))
    if cut.startswith('remove'):return ok&(d['j']!=int(cut[-1]))
    if cut.startswith('only'):return ok&(d['j']==int(cut[-1]))
    raise ValueError(cut)
def group(d,k,cut='all',flav='prime',by='j'):
    return [Epoch(d,select(d,z,cut),flav,by)for z in EP[k]]
def go():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    rules=sys.argv[2].split(',');keys=sys.argv[1].split(',')
    i,j=divmod(idx,len(keys));k=keys[j];r=rules[i]
    build(k,r)
    d=load(k,r)
    for f in ('prime','cool','mix'):
        for obj in group(d,k,flav=f):
            obj.test()
            print('valid',f,obj.npix,round(obj.S,3),flush=True)
if __name__=='__main__':go()
