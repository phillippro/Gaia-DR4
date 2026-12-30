"""Conditional velocity tests on Gl 229 Ba and Bb for a circumbinary companion.

Factor the 2-D velocity on each night into Bb minus Ba and one conditional
velocity (Ba after conditioning on that difference). This transformation
has determinant one even with fitted jitter. The unknown velocity offset
has the same flat measure for all models. Add the shared velocity variance
to the conditional common coordinate only. All velocities in m/s.
"""
import os
os.environ.update(GJ_PHASES='all',GJ_CLOCK='bary',BD_LINKS='more')
from mass_gap import *
from numpy.polynomial.legendre import leggauss
import csv,sys

def components(x,v,g):
    va,vb=np.moveaxis(cm.rv_e[None]**2+x[:,10,None,None]**2,-1,0)
    aa=cm.rv_y[None,:,0]-g+x[:,7,None]*v
    delta=cm.rv_y[None,:,1]-cm.rv_y[None,:,0]-v
    s=va+vb
    ldiff=-.5*(delta**2/s+np.log(s))
    return ldiff,aa+va/s*delta,va*vb/s

def validate(x,v,g,d,y,r,s):
    # Independently integrate a dense matrix for up to 16 draws.
    z=cm.rv_y[None]-g[:,:,None]-v[:,:,None]*(np.array([0.,1.])-x[:,7,None,None])
    result=[]
    for i in range(min(16,len(x))):
        w=np.diag((cm.rv_e**2+x[i,10]**2).ravel())+np.kron(np.eye(7),np.full((2,2),s*s))
        A=np.linalg.inv(w)
        beta=A.sum(0)@z[i].ravel()/A.sum()
        u=z[i].ravel()-beta
        result.append(-.5*(u@A@u+np.linalg.slogdet(w)[1]+np.log(A.sum())))
    calc=cm.velocity(x,v,g,s)
    np.testing.assert_allclose(result,calc[:len(result)],atol=1.e-8,rtol=2.e-11)
    return max(abs(np.array(result)-calc[:len(result)]))

def project(d,y,r,s,groups):
    # Sufficient statistics for marginalizing a flat overall velocity.
    rr=r+s*s;p=1./rr;w=p*y;b=w*y;ld=np.log(rr)
    def summed(u):return u.sum(1)
    def cmarg(b,p,w,ld):
        return -.5*(b-w*w/p+ld+np.log(p))
    a,h,c,l=map(summed,(b,p,w,ld))
    diff=summed(d);common=cmarg(a,h,c,l)
    yield 'all','all',common+diff
    for tag,ii in groups.items():
        if len(ii)==1:
            j=ii[0]
            z=cmarg(a-b[:,j],h-p[:,j],c-w[:,j],l-ld[:,j])
            ldif=diff-d[:,j]
        else:
            u,v,t,k=(summed(t[:,ii]) for t in (b,p,w,ld))
            z=cmarg(a-u,h-v,c-t,l-k)
            ldif=diff-summed(d[:,ii])
        yield 'common',tag,z+diff
        yield 'both',tag,z+ldif
        # The conditional common statistic depends on the fitted jitter.
        # It cannot be used on its own after throwing away the contrast.
    # Only differences are identifiable if all common velocities are
    # discarded. The common zeropoint then has no role in the experiment.
    yield 'contrast','only',diff

def evalset(key,m,rep,it,tag=''):
    bp.exact()
    orig=bp.D/('phases'+bp.SUFFIX)
    folder=STORE/'real' if key=='gap' else bp.D.parent/'outputs'/('paired'+bp.SUFFIX)
    cm.saved=hist.saved=bp.saved=folder
    cm.R=hist.R=bp.R=phase_orbit.R=(folder if key=='gap' else orig)
    H,Z=cm.group(None,'base',m,rep,int(key=='triple'),it+11*(key=='gap'))
    x=H['x'];v=H['v'];g=H['cm'];idx=H['sel']
    if key=='gap':
        q=1.-x[:,6]/H['total'];p=priors(q);use=p['positive']>0.
        lr=np.full(len(q),-np.inf)
        lr[use]=np.log(p['positive'][use]/p['flexible'][use])
        control=[u for u in bp.read(R/('normgap_base_%d_%d_%d.csv'%(m,rep,it+11))) if u['prior']=='positive']
    else:
        lr=0.
        control=bp.read(orig/('cm_base_%d_%d_%d_%d.csv'%(m,rep,int(key=='triple'),it)))
    ref={u['variant']:float(u['ln']) for u in control}
    assert all(abs(float(u['baseZ'])-Z)<1.e-6 for u in control)
    core=H['base']+lr-np.logaddexp(cm.velocity(x,v,g,0.),cm.velocity(x,v,g,300.))
    d,y,r=components(x,v,g)
    checks=[validate(x,v,g,d,y,r,s) for s in (0.,170.,300.)]
    pairs={str(j):[j] for j in range(7)}
    pairs.update({'01':[0,1],'34':[3,4],'56':[5,6]})
    rows=[];integ={};post={}
    def add(a,z,e):
        ll=z+core;L=logsumexp(ll);weights=np.exp(ll-L)
        eff=np.bincount(idx,weights=weights)
        kind,t=a
        err=''
        if kind=='all' and e in ref:
            err=abs(L-ref[e]);assert err<.0025,(e,err,L,ref[e])
        rows.append(dict(it=it,key=key,m=m,rep=rep,noise=e,kind=kind,group=t,baseZ=Z,
                    ln=L,ess=1./(weights@weights),ess_outer=1./(eff@eff),maximum=weights.max(),
                    top=eff.max(),origin300=weights@H['origin'],dense=max(checks),referr=err))
    for s in (0,75,100,150,200,250,300,400,500,600,800,1000,1500):
        for kind,t,z in project(d,y,r,s,pairs):
            if kind=='all' or (kind=='both' and len(t)==1 and s==300):
                keep=np.ones(7,bool)
                if t!='all':keep[int(t)]=False
                np.testing.assert_allclose(z,cm.velocity(x,v,g,s,keep),atol=5.e-7,rtol=2.e-10)
            add((kind,t),z,'shared%d'%s)
    # Same conditional prior as the original half-normal test. Evaluate
    # all deletions with identical abscissae and normalized log weights.
    u,w=leggauss(36);u=(u+1.)*1200.
    lw=np.log(w)-.5*(u/300.)**2;lw-=logsumexp(lw)
    for s,pk in zip(u,lw):
        for k,t,z in project(d,y,r,s,pairs):
            a=k,t
            if a not in integ:integ[a]=z+pk
            else:integ[a]=np.logaddexp(integ[a],z+pk)
    for a,z in integ.items():add(a,z,'half300')
    phase_orbit.R=orig
    dest='velocity_factors_%s%s_%d_%d_%d'%(tag,key,m,rep,it)
    assert len(rows)==22*14
    phase_orbit.write(dest,rows)
    print(dest,len(x),max(checks),max(a['referr'] for a in rows if a['referr']!=''),flush=True)
if __name__=='__main__':
    index=int(os.environ['SLURM_ARRAY_TASK_ID'])
    rep,m=divmod(index,2)
    for key in ('null','gap','triple'):evalset(key,m,rep,int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else '')

