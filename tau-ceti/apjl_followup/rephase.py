"""Searches relaxing the externally fixed ephemeris. Numerical, not posterior fits."""
from joint import *
from scipy.optimize._numdiff import approx_derivative
from time import monotonic

class Flexible:
    def __init__(self,r,blocks,limits,circ=False):
        self.blocks=blocks
        self.r=r
        self.circ=circ
        self.base=ephemeris(r)
        self.lo,self.hi=limits
        self.tem=np.r_[self.base[0],self.base[1:]] if not circ else self.base[:1]
        self.y=np.concatenate([a.u for a in blocks])
        self.bounds=(np.r_[-np.inf,-np.inf,self.lo],np.r_[np.inf,np.inf,self.hi])
        self.first=None
    def expand(self,x):
        return np.r_[x[0],0.,self.base[2]] if self.circ else x
    def __call__(self,x):
        p=self.expand(x)
        N=len(x)+1
        BB=np.zeros((len(self.y),N,6))
        j=0
        for a in self.blocks:
            l=a.count
            z=np.stack(a.raw(p,True)[:N],axis=1)
            BB[j:j+l,:,a.local]=a.clean(z.reshape(l,-1)).reshape(z.shape)
            j+=l
        return BB[:,0],list(BB[:,1:].transpose(1,0,2))
def ranges(r,zone):
    first=max(100.,r.P-2*r.dP)
    last=min(1000.,r.P+2*r.dP)
    e0=max(0.,r.e-2*r.de)
    e1=min(.90,r.e+2*r.de)
    if zone=='year':
        assert r.HD==10700
        first,last=310.,410.
    if zone=='wide':
        assert r.HD in [33564,113337]
        first,last=(330.,450.) if r.HD==33564 else (260.,390.)
        e0,e1=0.,.85
    if e1<1.e-5:
        return (np.array([first]),np.array([last])),True
    return (np.array([first,e0,-np.inf]),np.array([last,e1,np.inf])),False

def starts_for(call,fixed,more=1):
    r=call.r
    points=call.tem
    start=[]
    for q in [fixed,nominal(r,1),nominal(r,-1)]:
        h,x=locate(q)
        start.append((h,np.r_[x,points]))
    # Separate temporal modes with independent sky searches and both poles.
    # Use the rank of the projected signal as a deterministic prescreen.
    nP=(45 if call.hi[0]-call.lo[0]>60. else 13)*more if call.circ else (11 if call.hi[0]-call.lo[0]<60. else 23)*more
    periods=np.unique(np.r_[np.linspace(call.lo[0],call.hi[0],nP),call.base[0]])
    if call.circ:
        em=[[]]
    else:
        e0,e1=call.lo[1],call.hi[1]
        es=np.unique(np.r_[r.e,.6*e0+.4*e1]) if e1-e0<.005 else np.array([e0+.25*(e1-e0),e0+.74*(e1-e0)])
        em=[[e,w] for e in es for w in call.base[2]+np.arange(8*more)*(TWOPI/(8*more))]
    directions0=[locate(fixed),locate(nominal(r)),locate(nominal(r,-1))]+directions()
    bins={1:[],-1:[]}
    idx={h:np.flatnonzero([u==h for u,_ in directions0]) for h in bins}
    for P in periods:
        for ex in em:
            pt=np.array([P]+ex)
            B=call(pt)[0]
            score=choose(B,call.y,directions0)
            for h,option in idx.items():
                top=option[np.argmax(score[option])]
                bins[h].append((score[top],directions0[top][1],pt))
    for h,candidates in bins.items():
        candidates.sort(key=lambda u:-u[0])
        prev=[]
        span=call.hi[0]-call.lo[0]
        for score,x,pt in candidates:
            distinct=True
            for w in prev:
                if abs(pt[0]-w[0])/span>.085:continue
                if not call.circ and (abs(np.sin(.5*(pt[2]-w[2])))>.5 or abs(pt[1]-w[1])>.24):continue
                distinct=False
                break
            if not distinct:continue
            prev.append(pt)
            start.append((h,np.r_[x,pt]))
            if len(prev)>=((16 if span>60. else 7) if call.circ else 12)*more:break
        # Do not let a high score in a single time alias suppress coarse coverage.
        if not call.circ:
            for P in periods[::max(1,len(periods)//6)]:
                _,x,pt=next(it for it in candidates if it[2][0]==P)
                start.append((h,np.r_[x,pt]))
    return start

def freeorbit(r,blocks,zone='nominal',more=1,validate=False):
    limits,circ=ranges(r,zone)
    curve=Flexible(r,blocks,limits,circ)
    B,y=stack(blocks,curve.base)
    fixed,op=best_fixed(B,y,r)
    initial=full_gain(B,y,fixed)
    np.testing.assert_allclose(curve(curve.tem)[0],B,atol=1.e-9)
    candidates=starts_for(curve,fixed,more)
    if validate:
        hh,xx=candidates[0]
        pr=Profile(curve,hh)
        J=pr.jacobian(xx)
        fd=approx_derivative(pr.residual,xx,abs_step=np.r_[.0000001,.0000001,.00001,1.e-6,1.e-6][:len(xx)])
        diff=np.linalg.norm(J-fd,axis=0)/np.maximum(1.e-3,np.linalg.norm(J,axis=0))
        if max(diff)>1.e-3:print('Finite-difference tolerance',r.label,diff)
        assert np.linalg.norm(fd-J)<1.e-4*np.linalg.norm(J)
    sol=[]
    for h,xx in candidates:
        opt=fitter(curve,h,xx,bounds=curve.bounds,n=180)
        sol.append(opt)
    best=min(sol,key=lambda m:m['loss'])
    same=sum(x['loss']-best['loss']<1.e-4 for x in sol)
    if more==1 and (same==1 or not best['ok']):
        return freeorbit(r,blocks,zone,more=2)
    par=curve.expand(best['x'][2:])
    q=best['q']
    P,e,M=par
    t0=-P*((M+np.pi)%TWOPI-np.pi)/TWOPI
    gain=y@y-best['loss']
    assert gain>=initial-1.e-4
    result=dict(zone=zone,P=P,e=e,t0=t0,K_nom=r.K,nominal=r.P,p_lo=curve.lo[0],p_hi=curve.hi[0],
        e_lo=0. if circ else curve.lo[1],e_hi=0. if circ else curve.hi[1],common_gain=gain,nominal_gain=initial,
        improved=gain-initial,starts=len(candidates),converged=sum(o['ok'] for o in sol),repeats=same,
        best_ok=best['ok'],close_period_bound=(min(P-curve.lo[0],curve.hi[0]-P)<.001),
        **angles(q,P,e,r.plx))
    point=[]
    total=0.
    for a in blocks:
        result[a.key+'_gain']=u=a.gain(par,q)
        total+=u
        point.append(pd.DataFrame(dict(block=a.key,id=a.id,era=a.era,t=a.t+EPOCH,value=a.r0,
                                   error=a.sig,rephased=a.prediction(par,q))))
    np.testing.assert_allclose(total,gain,atol=1.e-6)
    for i,u in enumerate(q):result['q'+str(i)]=u
    return result,pd.concat(point,ignore_index=True)
def run(quick=False):
    rows=[];points=[]
    t=monotonic()
    for name,r in labels().items():
        if quick and name not in ['Tau Ceti','HIP 68895','HD 33564','HD 128198']:continue
        if name=='HD 82747' or (name.endswith(' OA') and name!='Beta Hyi OA'):continue
        s=visits(r.source_id,r.HIP,'frozen')
        for k in (['raw','visits'] if s.sid in ast.PRIOR or ast.eligible(s) else ['raw']):
            if quick and k=='raw' and s.sid in ast.PRIOR:continue
            variants=['base']
            if r.HD==190248:variants+=['omit']
            if r.HD in [33564,113337] and r.label in ['HD 33564','HD 113337']:variants+=['both']
            for variant in variants:
                parts=prepare(r,0,k,variant)
                for zone in ['nominal']+(['wide'] if r.HD in [33564,113337] else ['year'] if r.HD==10700 else []):
                    item,table=freeorbit(r,parts,zone,validate=True)
                    spec=dict(label=name,source_id=r.source_id,variant=variant,model=k,blocks=''.join(a.key for a in parts),
                              extrapolated=k!='raw' and not ast.eligible(s))
                    rows.append(dict(**spec,**item))
                    points.append(table.assign(**spec,zone=zone))
                    print(round(monotonic()-t),name,k,variant,zone,np.round([item[j] for j in
                        ['P','e','inc','alpha_mas','K','common_gain','improved']],3),item['repeats'],item['best_ok'])
    if not quick:
        save('joint_ephemeris',rows,16)
        save('joint_rephased',pd.concat(points,ignore_index=True),17)
if __name__=='__main__':run('--quick' in sys.argv)

