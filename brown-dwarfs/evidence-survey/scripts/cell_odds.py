"""Relative evidence of restricted mass fractions in actual joint fits.

The smaller state draws a completely unconditioned 7-D unit cube for
the extra orbit. A forward point whose resulting physical mass or period
is outside the specified bin has zero weight. The reverse state uses that
bin's normalized posterior. The Bennett solution is therefore Z(bin and
data) / Z(smaller). Divide by the normalized prior probability of the bin
*once*, outside the root. In particular a Luhman 16 angular amplitude
is not a mass fraction; the parallax and wide mass must be evaluated first.

All map models use a conditional Hill-truncated period prior. Fraction
bins alone have known prior volumes in that family. For those systems,
period-resolved summaries are only posterior quantiles and probabilities.
"""
from ratio import *
from scipy.stats import qmc
from math import log
sys.path.insert(0,str(D/'twins'))
import search as lu
import map_fit as mf

from region_bridge import one,validate

def twin(c,r,j,k,net,rng):
    i=1 if k-j==2 else 0
    a,b=lu.Likelihood(c,j),lu.Likelihood(c,k)
    col=a.dim if i else a.dim-7*len(a.planets)
    with np.load(lu.root(c,j,r)) as m:
        ii=resamp(m['w'],len(net),rng)
        u=lu.add_block(m['U'][ii],net,col)
        l=m['ll'][ii];z=float(m['logz'])
        np.testing.assert_allclose(lu.logvalues(a,m['U'][ii[:24]]),l[:24],atol=1.e-7)
    v=np.full(len(net),-np.inf);pp=np.zeros(len(v));fp=np.zeros(len(v))
    for n,x in enumerate(u):
        t=b(x)
        if t<=-1.e80:continue
        v[n]=t-l[n]
        pp[n]=b.u[14+7*i]
        fp[n]=b.o[6+i]/b.o[4+i]
    ok=np.isfinite(v);p0,p1=a.period
    assert ok.any() and (fp[ok]>=.001).all() and (fp[ok]<=.10).all()
    np.testing.assert_allclose(pp[ok],p0*np.exp(log(p1/p0)*net[ok,0]),rtol=1.e-10)
    with np.load(lu.root(c,k,r)) as m:
        sel=m['w']>1.e-15
        x=m['U'][sel];lh=m['ll'][sel];w=m['w'][sel];w/=w.sum()
        np.testing.assert_allclose(lu.logvalues(b,x[:24]),lh[:24],atol=1.e-7)
        rev=lh-lu.logvalues(a,drop(x,0,col))
        p=m['p'][sel];o=m['meta'][sel]
        mass=o[:,6+i];f=mass/o[:,4+i]
        t=p[:,14+7*i];am=p[:,17+7*i]
        np.testing.assert_allclose(f,am/o[:,27]/((t/365.25)**2*o[:,4+i]/lu.J)**(1./3.),rtol=1.e-10)
        delta=float(m['logz'])-z
    return (v,ii,rev,w,pp,fp,t,f,mass,am,delta,p0,p1)

def maps(key,c,r,j,k,net,rng):
    code,_=mf.setup(key);g=mf.folder(key,c)
    m=Model(code,data=mf.config_map(key,c,r%3))
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
    lib.set_hill(m.ptr,.4)
    def take(h):
        path,info=list(list_results(code,h,[g]))[r]
        assert int(info['task'])==5*r+h
        with np.load(path) as d:
            obj=Posterior(m,HOSTS[h],info['scale'],chart=d['chart'])
            w=probability(d['lw']);ok=w>1.e-15
            keep=d['logwt']-logsumexp(d['logwt'])>-70.
            ell=d['logl'][keep][ok]
            w=w[ok];w/=w.sum()
            u=d['u'][ok];x=d['x'][ok];meta=d['meta'][ok]
            jj=np.argsort(-w)[:48]
            val,vec=obj.batch(u[jj],True)
            np.testing.assert_allclose(val,ell[jj],rtol=1.e-10,atol=3.e-6)
            np.testing.assert_allclose(vec,x[jj],atol=2.e-6)
        return obj,u,x,meta,w,ell,info['logz']
    a,y,_,_,d,l,z=take(j)
    b,u,x,meta,w,rho,h=take(k)
    ii=resamp(d,len(net),rng)
    aug=insert(y[ii],net,j,a.n)
    v,X=b.batch(aug,True);v-=l[ii]
    rev=rho-a.batch(drop(u,j,a.n))
    col=a.n+7*j
    use=np.isfinite(v)
    pp,fp=([10.,.001]*np.exp(log(100.)*net[:,:2])).T
    np.testing.assert_allclose(X[use,col:col+2],np.log(np.c_[pp[use],fp[use]]),atol=1.e-7)
    t,f=np.exp(x[:,col:col+2]).T
    values=orbit_values(x,meta,HOSTS[k],m.nw,j)
    np.testing.assert_allclose(t,values['p'],rtol=2.e-8)
    np.testing.assert_allclose(f*meta[:,5],values['m'],rtol=1.e-8)
    return (v,ii,rev,w,pp,fp,t,f,values['m'],values['alpha']*1.e-3,h-z,10.,1000.)

def run(key,case,r,expo):
    islu=key=='lu'
    seed=199132+sum((j+1)*ord(x) for j,x in enumerate(key+case))*50+r
    rng=np.random.default_rng(seed)
    out=[];edge=[]
    for j,k in ([(0,2),(1,3),(0,1),(2,3)] if islu else [(0,2),(1,3)]):
        net=qmc.Sobol(7,scramble=True,seed=rng).random_base2(expo)
        v,ii,rev,w,pp,fp,t,f,mass,am,d,p0,p1=(twin(case,r,j,k,net,rng) if islu else maps(key,case,r,j,k,net,rng))
        assert np.isfinite(v).any() and np.isfinite(w).all() and (f>=.001-1.e-9).all() and (f<=.1+1.e-9).all()
        assert np.min(t)>=p0-1.e-6 and np.max(t)<=p1+1.e-6
        assert np.isfinite(am).all() and (am>0.).all()
        desc=dict(key=key,case=case,rep=r,seed=seed,j=j,k=k,side='B' if k-j==2 else 'A',
                  label={(0,2):'B0',(1,3):'AB_A',(0,1):'A0',(2,3):'AB_B'}[j,k],n=len(v),nested=d)
        grid=[]
        def bin_value(kind,a,b,x,y,prior):
            mask=(pp>=a)&(pp<b)&(fp>=x)&(fp<y)
            use=(t>=a)&(t<b)&(f>=x)&(f<y)
            row=one(prior,v,ii,rev,w,mask,use)
            row=dict(**desc,section=kind,day0=a,day1=b,q0=x,q1=y,prior=prior,**row)
            if row['post']>0:
                for col,vec in [('m',mass),('q',f),('amp',am),('p',t)]:
                    for h,u in zip(('05','16','50','84','95'),quant(vec[use],w[use],[.05,.16,.50,.84,.95])):
                        row[col+h]=u
            if prior is not None and 'lnBF' in row:
                row['ln_occupancy']=full+log(row['post']/prior) if kind!='full' else row['lnBF']
                row['gap']=abs(row['lnBF']-row['ln_occupancy'])
            out.append(row)
            return row
        base=bin_value('full',p0,p1,.001,.10,1.)
        full=base['lnBF']
        assert abs(base['post']-1.)<1.e-8
        qlist=np.array([.001,.003,.01,.03,.1])
        for x,y in zip(qlist,qlist[1:]):
            grid.append(bin_value('fraction',p0,p1,x,y,log(y/x)/log(100.)))
        assert abs(sum(x['post'] for x in grid)-1.)<1.e-8
        for x in (.005,.01,.02,.03):
            bin_value('above',p0,p1,x,.10,log(.10/x)/log(100.))
        bands=sorted(set([p0,p1]+[x for x in (10.,30.,100.,300.) if p0<x<p1]))
        timebins=[]
        for a,b in zip(bands,bands[1:]):
            pt=log(b/a)/log(p1/p0) if islu else None
            timebins.append(bin_value('period',a,b,.001,.1,pt))
            for x,y in zip(qlist,qlist[1:]):
                bin_value('grid',a,b,x,y,pt*log(y/x)/log(100.) if islu else None)
        assert abs(sum(x['post'] for x in timebins)-1.)<1.e-8
        accepted=[row for row in grid if 'lnBF' in row]
        fit=logsumexp([a['ln_joint'] for a in accepted])
        edge.append(dict(**desc,lnBF=full,discrepancy=fit-full,missing=len(grid)-len(accepted),
                         lost_mass=1.-sum(a['post'] for a in accepted),overlap=base['overlap']))
        print(edge[-1],flush=True)
    tag='%s_%s_%d'%(key,case,r)
    write('rcell_'+tag,out);write('rcheck_'+tag,edge)

if __name__=='__main__':
    validate()
    if len(sys.argv)>1:run(sys.argv[1],sys.argv[2],int(os.environ.get('SLURM_ARRAY_TASK_ID','0')),int(sys.argv[3]))

