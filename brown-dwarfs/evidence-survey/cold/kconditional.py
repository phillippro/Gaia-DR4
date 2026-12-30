"""Conditional orbit experiment for the LP 312-49 K velocities.

The normalized comparison is conditional on the astrometric branch with a
long photocentre orbit in B. The linear astrometric coefficients and
parallax are re-integrated for every short orbit, including the null. A
fresh conditional realization of the long Thiele-Innes matrix fixes the
line-of-sight velocity up to a common node sign. Both signs are integrated.
This is a sensitivity analysis given centroid assumptions, not a measurement
of a satellite mass, or posterior odds for detected multiplicity.
"""
from kcounter import *
from klike import Spectra,orbit_rv,check_rv
from itertools import product
import time
from scipy.special import logsumexp
import check
from scipy.optimize import brentq
from pathlib import Path
DIR=HERE/'conditional';RAW=ROOT.parent/'conditional'
SLOT=dict(zero=0,star=1,sub=2,planet=2,pair=2,both=3,restricted=2,broad=2)
RANGES=dict(sub=(.07,1.),planet=(1.,13.),pair=(13.,35.),both=(.07,13.),restricted=(.07,7.),broad=(.07,13.))
RJ=71492./149597870.7
CONDS=('base','tighter','looser','broad','shift','shape','share','lines','vary','tie','center')
def cname(q):
    return 'w12-fine-deltaPi'+dict(gaia='',ps='-ps',tm='-ps-tm',wise='-ps-tm-wise',long='-ps-tm-wise-span-diffuse',half='-ps-tm-wise-halfIR')[q]
def precise(t,p,e,f):
    m=T*((t/p+f+.5)%1.-.5)
    z=np.array([brentq(lambda u:u-e*math.sin(u)-r,-3.15,3.15,xtol=2.e-14)for r in m])
    h=np.sqrt(1.-e*e);g=T/p/(1.-e*np.cos(z))
    return np.c_[np.cos(z)-e,h*np.sin(z)],np.c_[-np.sin(z)*g,h*np.cos(z)*g]
check.orbit=precise
def system(q,n,branch,k,mp):
    # An astrometric short orbit is that of the more luminous component.
    # For Ba the subsystem total including the short perturber is held
    # fixed. This leaves the mass scale of the long orbit unchanged.
    a,b=(.03,13.)if k==0 else RANGES[branch]
    pmin,pmax=(.5,300.) if k==0 else (.18,90.) if branch=='broad'else (.5,40.)
    mn=a*(b/a)**q[:,0]
    p=pmin*(pmax/pmin)**q[:,1]
    M=mp+mn if k==0 else np.full(n,mp)
    rel=np.cbrt(M/J*(p/Y)**2)
    # Log P at fixed mass. For each P, normalize the truncated eccentricity
    # distribution separately. This separation cut is a geometry screen.
    emin=6.*RJ if k==0 else 3.*RJ
    emax=np.minimum(.7,1.-emin/rel)
    assert min(emax)>0.
    e=q[:,2]*emax
    v=np.c_[p,e,q[:,3]-.5,rel*mn/M,2.*q[:,4]-1.,T*q[:,5],T*q[:,6]]
    return v,mn,rel
def summary(longcode,h,U,LL,zz,branch,scale=70.):
    n=len(U);mask=SLOT[branch]
    h.model=mask
    params={}
    ar=[];errors=[0.]
    f=Spectra()
    for j,obj in enumerate(['A','B']):
        if mask&(1<<j):
            ref=scale if j else h.meta[2]*J
            v,m,s=system(zz[:,7*j:7*j+7],n,branch,j,ref)
            errors.append(check_rv(f.time[::13],f.dt[::13],v[:5]))
            params[obj]=v;params['mass'+obj]=m;params['rel'+obj]=s
        else:params[obj]=np.tile([1.,0.,0.,0.,0.,0.,0.],(n,1))
    # Verify joint prediction, including PS1, 2MASS and WISE correlations,
    # before and after applying the extra orbital displacements.
    h.model=0
    z0=np.array([h.eval(v)for v in U[:6]])
    err0=max(abs(z0-LL[:6]));assert err0<1.e-6,err0
    h.model=mask
    for j in range(4):
        h.u[14:21]=params['A'][j];h.u[21:28]=params['B'][j]
        ar.append(h.inspect(U[j]))
    return params,dict(err0=err0,qr=max(ar),rvcheck=max(errors))
def redraw(h,U,LL,params,seed):
    n=len(U);rnd=np.random.default_rng(seed)
    u=h.u;o=h.o;L=np.empty(n);Z=np.empty((n,8));X=np.empty((n,len(o)))
    eps=rnd.standard_normal((n,h.K+h.extra))
    for j,q in enumerate(U):
        u[14:21]=params['A'][j];u[21:28]=params['B'][j]
        u[30:30+h.K]=eps[j,:h.K];u[60:]=eps[j,h.K:]
        L[j]=h.eval(q);Z[j]=h.Z;X[j]=o
    g=L-LL
    assert np.all(np.isfinite(g))
    if not h.model:assert max(abs(g))<1.e-6
    # Reconstruct the photocentre and the two possible dynamical nodes.
    j=62+h.start
    M=X[:,j:j+4].reshape(-1,2,2)*Z[:,7,None,None]
    p,e,u,sd=Z[:,4:].T
    a=np.linalg.svd(M,compute_uv=False)[:,0]
    D=(a[:,None,None]**2)*np.eye(2)[None]-M.transpose(0,2,1)@M
    lam,Q=np.linalg.eigh(D);z=np.sqrt(np.maximum(lam[:,-1],0.))[:,None]*Q[:,:,1]
    z[z[:,0]<0]*=-1.
    assert np.max(abs(D-z[:,:,None]*z[:,None,:])/(1.+a**2)[:,None,None])<1.e-9
    pi=X[:,36];assert min(pi)>0.
    f=(a/pi)**3*(Y/p)**2*J
    return dict(ln=g,pi=pi,alpha=a,func=f,period=p,e=e,epoch=-p*u,z=z,mat=M)
def outer(d,t):
    n=len(d['pi'])
    # The orbit is slow. Compute velocities at each time and bound the
    # midpoint approximation with direct endpoint averages on a subset.
    def evalz(x,y):
        N=len(y)
        return track(dict(BP=d['period'][:N],Be=d['e'][:N],Bepoch=d['epoch'][:N],pi=d['pi'][:N]),
            d['mat'][:N],d['z'][:N],x)[1]/(1.-L_B)
    return np.column_stack([evalz(tt,d['pi'])for tt in t])
def fields(params):
    return {k+j:(v[:,j0] if j0<7 else params['mass'+k]) for k,v in params.items()if k in ('A','B')and 'mass'+k in params
           for j0,j in enumerate(('P','e','phase','length','ci','node','w','mass'))}
def prepare(d,params,f,branch,scale):
    # Dark, mass-ordered long companion in the main case. Its allowed
    # light stresses are evaluated independently from the short orbit.
    n=len(d['pi']);l=f.na
    x=np.zeros((n,len(f.time)))
    zz=np.zeros_like(x)
    slices=[slice(0,l),slice(l,None)]
    maxes={};o=np.empty_like(x[:,l:])
    for a in range(0,n,2048):
        b=slice(a,a+2048)
        subset={k:v[b] for k,v in d.items()}
        o[b]=outer(subset,f.time[l:])
        for j,member in enumerate('AB'):
            if SLOT[branch]&(1<<j):
                s=slices[j]
                x[b,s]=orbit_rv(f.time[s],f.dt[s],params[member][b])
    for j,k in enumerate('AB'):
        if 'mass'+k in params:
            Q=params[k]
            amp=T*KV*Q[:,3]*np.sqrt(np.maximum(1.-Q[:,4]**2,0.))/(Q[:,0]*np.sqrt(1.-Q[:,1]**2)*(1.-L_B))
            maxes[k+'K']=amp;maxes[k+'alpha']=Q[:,3]*d['pi']
    a=dict(Balpha=d['alpha'],pi=d['pi'],BP=d['period'])
    Mbb=minimum(scale/J,d['alpha'],d['pi'],d['period'])
    FL=Mbb/(scale+Mbb);sep=d['alpha']/d['pi']/FL
    ok=Mbb<=scale
    guard=np.full(n,1.e6)
    if 'massB'in params:
        guard=sep*(1.-d['e'])/(params['relB']*(1.+params['B'][:,1]))
    zz[:,l:]=o
    vA,vB=f.moments(x)
    if 'massA'in params:assert np.max(abs(vA)-2.*maxes['AK'])<1.e-7
    if 'massB'in params:assert np.max(abs(vB)-2.*maxes['BK'])<1.e-7
    return x,zz,ok,guard,dict(mbb=Mbb,FL=FL,apo_ratio=guard,deltaB=vB,deltaA=vA,deltaLong=f.moments(zz)[1],**maxes)
def integrate(f,v,o,err,**kw):
    return np.logaddexp(f.density(v+o,err,**kw),f.density(v-o,err,**kw))-np.log(2.)
def between(f,v,o,a,err):
    # Toy competitor with a different positive contribution of the outer
    # secondary to the K velocity in each epoch. Marginalize nodal sign.
    z=0.
    for r in (-1.,1.):
        x=v+(r*o);L=0.
        for aa in (.0,.25,.5):
            for bb in (.0,.25,.5):
                w=a[:,None]*(f.m==0)*aa+a[:,None]*(f.m==1)*bb
                t=(v*(1.-np.where(f.k,w/a[:,None],0.)))+r*o*(1.-w)
                L=L+np.exp(f.density(t,err))
        z=z+L
    return np.log(np.maximum(z/18.,1.e-300))
def laws(f,v,o,s,branch):
    # Additional differential scatter is assigned to B only. Offset
    # hypotheses add an independent N(0,5^2) km/s change to B.
    F=s['FL'][:,None];r=.20
    atten=np.where(f.k,1.-r,1.)
    return dict(base=integrate(f,v,o,1.5),tighter=integrate(f,v,o,.75),
        looser=integrate(f,v,o,2.5),broad=integrate(f,v,o,3.5),
        shift=integrate(f,v,o,1.5,drift=5.),shape=integrate(f,v,o,1.5,drift=2.),
        share=integrate(f,v,o,1.5,common=1.),lines=integrate(f,v*atten,o*(1.-r/F),1.5),
        vary=between(f,v,o,1./s['FL'],1.5),tie=integrate(f,v,o,1.5,tie=2.),
        center=integrate(f,v,o,1.5,tie=1.))
def drive(c,branch,N,rep,tag,scale,op='main',noise='std'):
    start=time.time();n=1<<N;name=cname(c)
    seed=nam('LP31249'+str(rep)+c+tag+branch+str(scale)+op+noise)
    idx=rep%(3 if c in ('gaia','ps') else 2)
    h=Test(name,2)
    z=qmc.Sobol(15,scramble=True,seed=seed).random_base2(N)
    with np.load(base(name,2,idx))as src:
        W=src['w'].cumsum();W/=W[-1];q=np.searchsorted(W,z[:,0])
        U=src['U'][q];L=src['ll'][q]
    params,diag=summary(c,h,U,L,z[:,1:],branch,scale)
    d=redraw(h,U,L,params,seed+1)
    f=Spectra(op,noise)
    v,o,ordered,guard,add=prepare(d,params,f,branch,scale)
    vals=laws(f,v,o,add,branch)
    assert list(vals)==list(CONDS)
    a=fields(params);a.update(add)
    a.update(ln=d['ln'],func=d['func'],longP=d['period'],longE=d['e'],longA=d['alpha'])
    weights={key:np.isfinite(d['ln']) if key=='all' else ordered if key=='order' else ordered&(guard>=float(key))for key in ('all','order','5','8')}
    path=tag+'_'+c+'_'+branch+'_'+str(rep)+'_'+str(int(scale))+'_'+op+'_'+noise
    output=[];ts=[]
    for cut,mask in weights.items():
        for t,g in [('sky',np.zeros(n))]+list(vals.items()):
            x=np.where(mask,d['ln']+g,-np.inf);ell=logsumexp(x)
            w=np.exp(x-ell)
            rs=dict(case=c,branch=branch,rep=rep,origin=idx,scale=scale,recipe=op,noise=noise,seed=seed,condition=cut,test=t,n=n,
                rate=np.mean(mask),logint=ell-np.log(n),ess=1./(w@w),peak=max(w),half=abs(logsumexp(x[:n//2])-logsumexp(x[n//2:])),**diag)
            if cut=='5' and t in ('sky','base','tighter','looser','shift','lines'):
                for k in ('mass','P','e','alpha','K'):
                    for host in 'AB':
                        nm=host+k
                        if nm in a:qstats(rs,nm,w,a[nm])
                for nm in ('deltaB','deltaA','deltaLong','mbb','longP','longE'):qstats(rs,nm,w,a[nm])
            output.append(rs)
    DIR.mkdir(exist_ok=True);RAW.mkdir(exist_ok=True,parents=True)
    write(DIR/(path+'.csv'),output)
    np.savez(RAW/(path+'.npz'),**a,**{'l'+c:v for c,v in vals.items()})
    b=next(r for r in output if r['condition']=='5'and r['test']=='base')
    print(path,diag,'seconds',time.time()-start,'ESS',b['ess'],'logint',b['logint'],'peak',b['peak'],b.get('Bmass50','-'),b.get('BP50','-'),flush=True)
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,n,c,k,b,op,noise=sys.argv[1:8]
    cases=list(product(c.split(','),k.split(','),b.split(','),op.split(','),noise.split(',')))
    r,j=divmod(idx,len(cases))
    t,m,s,o,u=cases[j];drive(t,m,int(n),r+int(sys.argv[8]),tag,float(s),o,u)
if __name__=='__main__':main()
