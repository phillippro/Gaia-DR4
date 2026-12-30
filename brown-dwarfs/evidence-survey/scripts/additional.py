"""Four more systems with available wide-orbit inputs from the first survey.
Fit the original observations using the same normalized A, B, AB, AA hypotheses.
For Gl 229 an additional body would orbit the Ba+Bb pair. The primary
period prior requires its pericentre to be at least 3 inner semimajor axes.
"""
from ratio import *
import sample
from check_model import validate
from condition import design
import time
extra=['33632','19467','42581','174429']
binary=12.1346
class Wide(sample.Posterior):
    radius=3.
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.loc=self.n+7*self.h.index('B') if self.m.k=='42581' and 'B' in self.h else -1
    def adjust(self,u):
        l=self.loc
        if l<0:return u
        # a_peri >= R a_bin, where M_bin=(1-f)*M_B.
        y=u.copy();f=.001*np.exp(np.log(100.)*u[...,l+1]);e=self.emax*u[...,l+2]
        low=np.log(binary/10.)+1.5*np.log(self.radius/(1.-e))+.5*np.log1p(-f)
        g=low/np.log(100.)
        y[...,l]=g+(1.-g)*u[...,l]
        return y
    def maps(self,U):return super().maps(self.adjust(U))
    def __call__(self,u):return super().__call__(self.adjust(u))
def verify():
    ans=[]
    for k in extra:
        v=validate(k);print(v,flush=True)
        m=Model(k);x,L,W,Q,c,ok=design(m)
        assert ok,(k,c)
        U=np.random.default_rng(41505).random((256,m.nw+7+3+m.nj+int(m.isgr.any())))
        q=Wide(m,'B')
        v.update(center=c,verified=q.verify(),image_dimension=len(m.d['xy']),parallax=float(x[-1]))
        if k=='42581':
            x=q.maps(U);f=np.exp(x[:,m.nw+1]);e=x[:,m.nw+2]
            p=np.exp(x[:,m.nw]);y=(p/binary)**(2./3.)*(1.-e)/(1.-f)**(1./3.)
            assert min(y)>2.999999 and max(p)<1000.
            v.update(pericentre_low=y.min(),max_period=p.max())
        ans.append(v)
    write('added_check',ans)
def fit(i):
    rep,ix=divmod(i,20);j,a=divmod(ix,4)
    k=extra[a]
    sample.Posterior=Wide
    sample.run(k,j,652501+i,[640,740,1000][rep],['rwalk','rslice','rwalk'][rep],
        [1.,.94,1.06][rep],'base',None,'added',.054,76+rep*9)
def summary(a,n=6144):
    k=extra[a];m=Model(k);rows=[];orbits=[];diagnostics=[];rng=np.random.default_rng(7199+a)
    zs=[]
    for j,h in enumerate(HOSTS):
        X,M,w,z,Z,E=load(k,j,['added'],3);zs.append(z)
        r=dict(hd=k,model=j,n=len(X),ess=ess(w),logz=z,delta=z-zs[0],z1=Z[0],z2=Z[1],z3=Z[2],
               spread=np.ptp(Z),nominal=np.linalg.norm(E)/len(E),above160=w@(M[:,0]>160.),above300=w@(M[:,0]>300.))
        for name,u in [('a',M[:,0]),('e',M[:,1]),('MB',M[:,5]),('MA',M[:,4]),('plx',M[:,7]),('image_noise',X[:,m.nw+7*len(h)+1])]:
            for tag,value in zip(['16','50','84'],quant(u,w,[.16,.50,.84])):r[name+tag]=value
        rows.append(r)
        for t,side in enumerate(h):
            d=orbit_values(X,M,h,m.nw,t)
            rec=dict(hd=k,model=j,index=t,side=side)
            for key in ('p','m','K','e','i','alpha','apo','limit','a'):
                for tag,z0 in zip(('16','50','84','95'),quant(d[key],w,[.16,.5,.84,.95])):rec[key+tag]=z0
            rec.update(pass_apo=w@(d['apo']<=d['limit']))
            if k=='42581' and side=='B':
                a1=(d['p']/binary)**(2./3.)*(1.-d['e'])/(1.-d['m']/M[:,5])**(1./3.)
                assert min(a1)>2.99999999
                rec.update(min_ratio=min(a1),p_less100=w@(d['p']<=100.))
            orbits.append(rec)
    for rep in range(3):
        V={};L={};targets={};base={}
        for j,h in enumerate(HOSTS):
            path,d=list(list_results(k,j,['added']))[rep];base[j]=d['logz']
            with np.load(path) as u:
                p=Wide(m,h,d['scale'],chart=u['chart']);targets[j]=p
                sel=resamp(probability(u['lw']),n,rng);V[j]=u['u'][sel]
                L[j],X=p.batch(V[j],True)
                np.testing.assert_allclose(X,u['x'][sel],rtol=1.e-8,atol=1.e-6)
                ok=np.isfinite(u['logwt'])&(u['logwt']-logsumexp(u['logwt'])>-70.)
                np.testing.assert_allclose(L[j],u['logl'][ok][sel],rtol=1.e-8,atol=1.e-5)
        for lo,hi,pos in EDGES:
            fwd=np.concatenate([targets[hi].batch(insert(V[lo],rng.random((n,7)),pos,m.nw))-L[lo] for _ in range(5)])
            rev=L[hi]-targets[lo].batch(drop(V[hi],pos,m.nw))
            if hi==4:rev=np.r_[rev,L[hi]-targets[lo].batch(drop(V[hi],0,m.nw))]
            ln,overlap=ratio(fwd,rev)
            diagnostics.append(dict(hd=k,rep=rep,lo=lo,hi=hi,n=n,ln_ratio=ln,overlap=overlap,nested=base[hi]-base[lo]))
    write('added_summary_'+k,rows);write('added_orbits_'+k,orbits);write('added_overlap_'+k,diagnostics)
    print(k,np.round(np.array(zs)-zs[0],4))
if __name__=='__main__':
    if sys.argv[1]=='check':verify()
    elif sys.argv[1]=='summary':summary(int(sys.argv[2]))
    else:fit(int(sys.argv[1]))
