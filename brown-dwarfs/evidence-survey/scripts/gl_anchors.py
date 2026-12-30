"""Prior partition for Gl 229 A. Preserve the original five models and use
a normalized gap at 120–124 d. AA is symmetric, so the exactly-one case
must have a factor 2. Explicitly include the mass range below 0.03 MJ as
a sensitivity test. Do not apply an external posterior to the same RVs.
"""
from additional import *
from gl229_rv import readpair,setup,likelihood
from scipy.special import logsumexp
K='42581'
bounds={'c':(120.,124.),'yr':(365.25636/3.,)*2,'lit':(121.93,121.93),'none':(10.,1000.)}
edges=[10.,120.,124.,430.,510.,560.,600.,640.,1000.]
parts=['short','c','middle','471','526','579','620','long']
bounds.update({l:tuple(edges[i:i+2]) for i,l in enumerate(parts)})
w0=np.log(124./120.)/np.log(100.)
def weight(l):
    if l=='gap':return 1.-w0
    a,b=bounds[l];return np.log(b/a)/np.log(100.)
class Anchors(Wide):
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        super().__init__(m,h,scale,'base',chart)
        self.gap=[]
        if preset=='base':return
        band1,band2,low=preset.split('_')
        for r,s in enumerate(h):
            if s!='A':continue
            label=(band1,band2)[r];idx=r*7
            if label=='gap':
                self.gap.append(self.n+idx)
            else:
                a,b=bounds[label]
                self.zero[idx]=np.log(a);self.span[idx]=np.log(b/a)
            if low=='small' and r==0:
                self.zero[idx+1]=np.log(.003);self.span[idx+1]=np.log(10.)
            if low=='circular' and r==0:self.span[idx+2]=0.
    def adjust(self,u):
        q=super().adjust(u)
        if self.gap:
            q=q.copy()
            for ix in self.gap:
                val=q[...,ix]*(1.-w0)
                q[...,ix]=np.where(val<np.log(12.)/np.log(100.),val,val+w0)
        return q
def subset(name):
    d=config(K)
    if name=='all':return d
    key=d['ins'];assert len(key)==len(d['j0'])
    keep=np.ones(len(key),bool)
    if name=='noPFS':keep=key!='PFS2'
    elif name=='noHARPS':keep=~np.char.startswith(key.astype(str),'HARPS')
    elif name=='noHIRES':keep=~np.char.startswith(key.astype(str),'KECK')
    else:raise ValueError(name)
    rows=keep[d['ii']];ix=np.cumsum(keep)-1
    for f in ['tr','yr','er','ii']:d[f]=d[f][rows]
    d['ii']=ix[d['ii']]
    for f in ['j0','jprior','ins']:d[f]=d[f][keep]
    assert len(d['tr'])=={'noPFS':398,'noHARPS':217,'noHIRES':362}[name]
    return d
def plan():
    calls=[]
    def add(j,a='none',b='none',m='main',sel='all'):
        calls.append((j,a,b,m,sel))
    # These are the central fits, ordered to diagnose the broad-search problem first.
    for j in (1,3):
        for a in ['c','gap']:add(j,a)
    for a in ('yr','lit'):
        add(1,a)
    for j in (1,3):
        for a in ['c','gap']:add(j,a,m='small')
    for b in parts:add(4,'c',b)
    add(4,'gap','gap')
    for a in parts:
        if a!='c':add(1,a)
    for sel in ('noPFS','noHARPS','noHIRES'):
        add(0,sel=sel)
        for a in ('c','yr'):add(1,a,sel=sel)
    for a in ('yr','c'):add(1,a,m='circular')
    assert len(set(calls))==len(calls)==37
    return calls
def folder(i):return 'anchors%02d'%i
def verify():
    rows=[]
    rng=np.random.default_rng(871712)
    for i,(j,a,b,low,s) in enumerate(plan()):
        m=Model(K,data=subset(s))
        h=HOSTS[j];tag='_'.join((a,b,low));u=Anchors(m,h,1.,tag)
        err=u.verify()
        v=u.maps(rng.random((2000,u.dim)))
        for k,side in enumerate(h):
            ix=m.nw+k*7;per=np.exp(v[:,ix])
            if side=='B':
                assert np.all((per/binary)**(2./3.)*(1.-v[:,ix+2])>=3.*(1.-np.exp(v[:,ix+1]))**(1./3.))
                continue
            band=(a,b)[k]
            if band=='gap':assert not np.any((per>120.)&(per<124.))
            else:
                l,r=bounds[band];assert per.min()>=l-1.e-6 and per.max()<=r+1.e-6
        rows.append(dict(i=i,j=j,preset=tag,instruments=s,nrv=m.nr,verify=err))
    assert np.isclose(sum(weight(p) for p in parts),1.)
    assert np.isclose(weight('gap')**2+w0*w0+2*w0*weight('gap'),1.)
    write('anchor_checks',rows)
def run(idx):
    rep,i=divmod(idx,len(plan()))
    j,a,b,low,s=plan()[i]
    sample.Posterior=Anchors
    sample.run(K,j,871800+idx,[640,760,960,1100][rep],['rwalk','rslice','rwalk','rslice'][rep],
            [1.,.95,1.03,1.08][rep],'_'.join([a,b,low]),None,folder(i),.064,74+rep*7,data=subset(s))
def analyze(i):
    j,a,b,low,s=plan()[i]
    X,M,w,z,Z,E=load(K,j,[folder(i)],2)
    h=HOSTS[j];d=dict(i=i,j=j,a=a,b=b,mass=low,subset=s,logz=z,ess=ess(w),nruns=len(Z),spread=np.ptp(Z),nominal=np.linalg.norm(E)/len(E))
    for l,val in enumerate(Z):d['z%d'%(l+1)]=val
    for k,side in enumerate(h):
        sol=orbit_values(X,M,h,9,k)
        for key in ('p','m','K','e','alpha','i'):
            for name,val in zip(['025','16','50','84','975'],quant(sol[key],w,[.025,.16,.5,.84,.975])):
                d['%s%d_%s%s'%(side,k,key,name)]=val
        if side=='A' and k==0:
            d['fraction_shorter_year3']=w@(sol['p']<365.25636/3.)
            d['fraction_below_04']=w@(sol['m']<.04)
            d['yr3_sigma']=abs(d['A0_p50']-365.25636/3.)/max(.0001,.5*(d['A0_p84']-d['A0_p16']))
        if side=='B':
            # The spectra and the imaging/stellar RVs are conditionally
            # independent. Reuse the Ba/Bb pairs only here, once.
            m=Model(K);rng=np.random.default_rng(954113+i);idx=resamp(w,8192,rng)
            t=readpair()[0];v=np.concatenate([predict(m,X[u],h,t)[2][:,:,2] for u in np.array_split(idx,12)])
            v-=v.mean(1)[:,None]
            for nm,args in [('var',{}),('shared',{'shared':300.})]:
                pp=setup(**args);y=np.concatenate([logsumexp(likelihood(r,pp),axis=1) for r in np.array_split(v,22)])
                y-=logsumexp(pp[5]);W=probability(y)
                d['rvshift_'+nm]=logsumexp(y)-np.log(len(y));d['rvess_'+nm]=ess(W)
                d['rvm50_'+nm]=quant(sol['m'][idx],W,.5)
    write('anchor_%02d'%i,[d])
if __name__=='__main__':
    if sys.argv[1]=='check':verify()
    elif sys.argv[1]=='summary':analyze(int(sys.argv[2]))
    else:run(int(sys.argv[1]))
