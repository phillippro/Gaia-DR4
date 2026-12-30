"""Conditioned short-period extension. All likelihoods read only scan, RV
and optional image-level data. Catalogue elements can set a nuisance clock.
"""
import os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'extended'))
import analysis as an
from analysis import ll,ex,sr,ce,read,write,parse,math,J,KV,Y,T,np
import ctypes as ct
I=HERE/'input';ST=HERE/'results'
LIST=read(HERE/'targets.csv')
primary={r['key']:r['case'] for r in LIST}
systems={r['key']:r for r in LIST}
nss={r['key']:r for r in read(I/'nss.csv')}
ll.GA.update({r['source_id']:r for r in read(I/'perspective.csv')})
ll.SCALES.update({k:(float(r['fiducial_A_solar']),float(r['fiducial_B_jupiter'])) for k,r in systems.items()})
ll.SYSTEMS.update(systems)
ll.D=ex.D=I
def kepler(t,p,e,t0):
    M=T*((t-t0)/p+.5-((t-t0)/p+.5)//1.-.5)
    x=M+.85*np.copysign(e,M)
    for n in range(16):
        v=(x-e*np.sin(x)-M)/(1.-e*np.cos(x));x-=v
        if np.max(abs(v))<1.e-13:break
    assert np.max(abs(x-e*np.sin(x)-M))<1.e-10
    return np.c_[np.cos(x)-e,np.sqrt(1.-e*e)*np.sin(x)]
def center(d):
    # Subtract a deterministic vector in the column space of the eight
    # unconstrained positions and motions. Retain the shifts for other fits.
    t,u,v,y,_,_,_,b,w,_,_=d.T
    m=t*w/Y
    A=np.c_[u,v,u*m,v*m,b*w*u,b*m*u,b*w*v,b*m*v]
    co,_,rank,_=np.linalg.lstsq(A,y,rcond=None)
    assert rank==8
    d[:,3]-=A@co
    return co
def setup(case):
    k,tags=parse(case)
    task=an.original(case)
    K,x,ng,im,t,V,src,meta=task
    assert K in (15,19) and not im
    if 'rvs' not in tags and len(V)==1:
        # A single velocity and its uninformative zero point integrate to unity.
        task=K,x,ng,im,t,V[:0],[],meta
    if 'nss' in tags and nss[k]['body']=='A':
        meta[9:12]=ll.qrow(nss[k],'period','eccentricity','t_periastron')
    if 'jerk' in tags:
        width=dict(w01=2.,w02=.5,w14=2.,w18=.4,w30=1.,w32=.4,w33=4.,w34=1.).get(k,.15)
        meta[5]=width;meta[7]=.5*width
    return task
ll.setup=setup
class Fit(ex.Extended):
    def __init__(self,case,model=0):
        super().__init__(case,model)
        k=self.key;tags=self.tags
        assert not self.law
        self.corr=center(self.data)
        if 'nss'in tags:
            for label,F in self.xy:
                if label=='ephem':F*=5.  # normalized priors with width 15 mas
            if k=='w21' and 'bare' not in tags:
                # A clock from independent velocities, never new scan weights.
                # Nuisance linear sky amplitudes here. Fit physically in joint21.
                t,u,v,y,s,pf,c,b,d,l,_=self.data.T
                p,e,t0=331.526,.9462,2459962.586-ll.JD
                X=kepler(t,p,e,t0)
                self.xy.append(('p331',.35*np.c_[u*X[:,0],u*X[:,1],v*X[:,0],v*X[:,1]]*((1.-b)*d)[:,None]))
        if 'angleB' in tags:
            t,u,v,y,s,pf,c,b,d,l,_=self.data.T;theta=np.arctan2(u,v)
            self.xy.append(('K35',1.5*b[:,None]*np.c_[np.sin(3*theta),np.cos(3*theta),np.sin(5*theta),np.cos(5*theta)]))
        self.rebuild()
        if 'equal' not in tags:
            self.bound=[(a,(.03/J)*self.meta[2]**(-2./3),math.log(13./.03)) if a==14 else (a,v,w)for a,v,w in self.bound]
        if 'onlyA' in tags or 'onlyB' in tags:
            assert self.model in (0,1,2)
            lo,hi=10.,3000.
            self.period=(lo,hi);self.lb=math.log(hi/lo);self.Aband=(10.,300.)
            self.bound=[(a,.0003*self.meta[2+(a==21)]**(1./3),math.log(.8/.0003)) for a,v,w in self.bound]
    def rebuild(self):
        self.engine.ps_free(self.ptr);self.ptr=None
        self.cols=np.ascontiguousarray(np.column_stack([a[1] for a in self.xy]) if self.xy else np.zeros((len(self.data),0)))
        self.extra=self.cols.shape[1]
        assert self.extra<=(16 if self.K==15 else 12)
        self.ptr=self.engine.ps_create(self.ng,0,len(self.rv),self.K,0,
                self.data.ctypes.data,self.rv.ctypes.data,self.meta.ctypes.data)
        self.engine.ps_attach(self.ptr,self.extra,0,self.cols.ctypes.data)
        self.u=np.pad(self.u[:60],(0,self.extra));self.o=np.pad(self.o[:62],(0,self.extra))
        self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if 'nss' in self.tags:x['alpha_nss_at_mean']*=5.
        for j,(lab,h) in enumerate(self.xy):
            if lab!='p331':continue
            x['alphaA_331']=.35*np.linalg.svd((w@m[:,62+4*j:66+4*j]).reshape(2,2),compute_uv=False)[0]
        x.update(A_min=.03 if 'equal' not in self.tags else .001*self.meta[2]*J,
                 A_max=13. if 'equal' not in self.tags else .1*self.meta[2]*J,
                 B_min=.001*self.meta[3]*J,B_max=.1*self.meta[3]*J)
sr.Likelihood=ce.Extended=Fit
sr.ROOT=HERE.parent/'outputs'/'cold'
sr.S=ST
def main():
    ST.mkdir(exist_ok=True)
    action,spec=sys.argv[1:3];idx=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    cases=[primary.get(t,t) for t in (list(primary) if spec=='full' else spec.split(','))]
    if action=='check':
        rows=ce.run(cases,int(sys.argv[3]))
        print(len(rows),max(r['max_diff'] for r in rows),flush=True)
        write(HERE/sys.argv[4],rows);return
    if action=='info':
        for k in cases:
            g=Fit(k,3);print(k,g.K,g.extra,len(g.rv),g(np.full(g.dim,.41)))
        return
    runs=int(sys.argv[3]);start=int(sys.argv[4])
    if action=='estimate':
        i,j=divmod(idx,4);sr.one(cases[i%len(cases)],j,start+i//len(cases),runs)
    elif action=='bridge':sr.bridge(cases[idx%len(cases)],start+idx//len(cases),runs)
    else:raise ValueError(action)
if __name__=='__main__':main()
