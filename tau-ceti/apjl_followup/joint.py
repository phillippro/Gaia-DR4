"""Conditional common physical orbits, shared among missions and spectrographs.
All repeated reductions of an observable are alternatives, never added together.
"""
from paths import *
from physical import *
import astrometry as ast
import velocities as vel
import hip,rvs
from kepler import velmat,design,constants,unit_rv
from functools import lru_cache
from types import SimpleNamespace
from scipy.linalg import solve_triangular
import sys
class Block:
    """An observable with its own nuisance columns, scale, and epoch grid."""
    def __init__(self,key,dt,y,X,s,g,plx,L=None,W=None,era=None,ident=None):
        self.key=key
        self.t=np.array(dt)
        self.rv=(L is None)
        self.L=L
        self.plx=plx
        self.y=np.array(y)
        self.X=np.array(X)
        self.sig=np.broadcast_to(s,self.y.shape).copy()
        assert np.isfinite(self.sig).all() and (self.sig>0).all()
        self.g=np.array(g)
        self.W=W
        self.era=era if era is not None else np.repeat(key,len(y))
        self.id=ident if ident is not None else np.arange(len(y)).astype(str)
        A=self.whiten(self.X)
        self.U,R=np.linalg.qr(A)
        self.bin=np.linalg.solve(R,self.U.T)
        self.r0=self.project(self.y)
        self.u=self.whiten(self.r0)
        self.count=len(self.y)
        self.local=np.s_[4:6] if self.rv else np.s_[:4]
    def whiten(self,v):
        if self.W is not None:return self.W@v
        return v/self.sig if v.ndim==1 else v/self.sig[:,None]
    def project(self,v):
        return v-self.X@(self.bin@self.whiten(v))
    def clean(self,v):
        t=self.whiten(v)
        return t-self.U@(self.U.T@t)
    def raw(self,p,jac=False):
        mat=dynamical(self.t,p,self.plx,self.rv,jac)
        def shape(v):
            if self.rv:return v
            return sky_matrix(v,self.L)
        if jac:return [shape(z) for z in [mat[0]]+mat[1]]
        return shape(mat)
    def fixed(self,p):
        B=np.zeros((self.count,6))
        B[:,self.local]=self.clean(self.raw(p))
        return B
    def prediction(self,p,q):
        return self.project(self.raw(p)@q[self.local])
    def gain(self,p,q):
        z=self.whiten(self.prediction(p,q))
        return (2.*self.u-z)@z

@lru_cache(None)
def visits(sid,hipno,mode):return ast.load_star(sid,hipno,mode,refresh=True)
@lru_cache(None)
def ground():return out('velocities')
@lru_cache(None)
def space():
    # The six early DataLink sources are compared with the full set in rvs.py.
    return rvs.filter_rows(read(RAW/'velocity6.raw'))
def labels():return {r.label:r for r in out('orbits').itertuples()}
def veldata(r,mode='primary'):
    d=vel.select(ground(),r.HD,mode)
    nrot=2 if r.HD==128898 else 0
    return d,nrot
def rvground(r,variant='base'):
    mode='omit_single_night' if variant=='omit' else 'primary'
    d,nrot=veldata(r,mode)
    if not len(d):return
    shift=(variant=='slope')
    X=vel.nuis(d,shift,nrot)
    sig=np.zeros(len(d))
    for s,z in d.groupby('series'):
        F=vel.nuis(z,shift,nrot)
        ff=np.c_[F,velmat(z.t.values,r.P,r.e,r.t0)]
        dev=z.rv.values-ff@np.linalg.lstsq(ff,z.rv.values,rcond=None)[0]
        sig[z.index]=max(np.linalg.norm(dev)/np.sqrt(len(z)-ff.shape[1]),np.median(z.sigma))
    return Block('V',d.t.values-EPOCH,d.rv.values,X,sig,d.night.values,r.plx,era=d.era.values,ident=d.night.astype(str).values)
def rvspace(r):
    d=rvs.data(space(),r.source_id)
    if len(d)<4:return
    jit=rvs.assess(r,d)[0]['jitter']
    s=np.hypot(d.sigma.values,jit)
    return Block('R',d.t.values-EPOCH,d.rv.values,np.ones((len(d),1)),s,np.r_[0,np.cumsum(np.diff(d.t)>7.)],r.plx,
                 ident=d.transit_id.values)
def gaia(r,m,k,variant):
    mode='perspective' if variant=='perspective' else 'frozen'
    s=visits(r.source_id,r.HIP,mode)
    name='cubic' if r.label=='HD 113337' and variant!='nojerk' else 'five'
    X=ast.nuisance(s,r,name)
    Xn=np.c_[X,np.ones(len(X))]
    if variant=='offset':X=Xn
    F=np.c_[Xn,design(s,r)]
    noise=vel.residual(F,s.y[:,m])
    sd=np.linalg.norm(noise)/np.sqrt(len(s.a)-F.shape[1])
    W=None
    if variant=='cluster':
        # Equal variance, within a seven-day group correlation fixed at 0.5.
        C=(np.eye(len(X))+(s.g[None,:]==s.g[:,None]))*.5
        W=solve_triangular(np.linalg.cholesky(C),np.eye(len(X)),lower=True)/sd
    y=s.y[:,m]-s.corr(ast.coefficients(s.sid,m,k)[0])
    return Block('G',s.a.year_offset.values*Y,y,X,sd,s.g,r.plx,s.X[:,:2],W=W,ident=s.a.transit_id.astype(str).values)
def prepare(r,m,k,variant='base'):
    a=gaia(r,m,k,variant)
    h=hip.mission(r.HIP,'Hip1' if variant=='hip1' else 'primary')
    z=Block('H',h.t,h.y,h.X,h.err,h.g,r.plx,h.X[:,:2],W=h.W,era=h.d.consortium.values,ident=h.d.ordinal.astype(str).values)
    parts=[a,z]
    v=rvground(r,variant)
    if v is not None:parts.append(v)
    if v is None or variant=='both':
        rv=rvspace(r)
        if rv is not None:parts.append(rv)
    return parts
def stack(blocks,p):
    return np.vstack([a.fixed(p) for a in blocks]),np.concatenate([a.u for a in blocks])
def full_gain(B,y,q):
    v=B@q
    return (2.*y-v)@v
def fixedorbit(r,blocks,details=False):
    p=ephemeris(r)
    B,y=stack(blocks,p)
    main,qrev=nominal(r),nominal(r,-1)
    cand=[main,qrev]
    best=[];record=dict()
    for sign,q in zip(['plus','minus'],cand):
        v=B@q
        scale=max(0.,(v@y)/(v@v))
        record[sign]=full_gain(B,y,q)
        best.append(((v@v)*scale**2,scale,q,sign))
    gain,f,q,sign=max(best,key=lambda a:a[0])
    k=int(np.argmax([record['plus'],record['minus']]))
    model=cand[k]
    record.update(node_sign=['plus','minus'][k],fixed_gain=full_gain(B,y,model),
       scale_sign=sign,scaled_gain=gain,scale=f,scaled_K=f*r.K)
    fit,opt=best_fixed(B,y,r)
    agn=full_gain(B,y,fit)
    info=angles(fit,r.P,r.e,r.plx)
    record.update(**info,**opt,common_gain=agn,P=r.P,e=r.e,nom_K=r.K,nom_alpha=r.alpha,plx=r.plx)
    assert agn>=gain-1.e-4
    freegain=0.
    rows=[];off=0
    for a in blocks:
        sub=B[off:off+a.count]
        off+=a.count
        key=a.key
        unc=np.linalg.lstsq(sub,a.u,rcond=None)[0]
        freegain+=full_gain(sub,a.u,unc)
        vv=sub@main
        val=vv@a.u/(vv@vv)
        err=1./np.linalg.norm(vv)
        rec={'n':a.count,'noise':np.median(a.sig),'scale':val,'err':err,'null':a.u@a.u}
        z=dict(independent=unc,fixed=model,scaled=q*f,common=fit)
        for col,v in z.items():
            rec[col]=full_gain(sub,a.u,v)
            assert abs(rec[col]-a.gain(p,v))<1.e-4
        record.update({key+'_'+name:val for name,val in rec.items()})
        if details:
            t=pd.DataFrame(dict(block=key,id=a.id,era=a.era,group=a.g,t=a.t+EPOCH,
                   value=a.r0,error=a.sig,template=a.prediction(p,main)))
            for name,v in z.items():t[name]=a.prediction(p,v)
            rows.append(t)
    record['independent_gain']=freegain
    record['gap']=freegain-agn
    record['null_y2']=y@y
    for j,z in enumerate(fit):record['q'+str(j)]=z
    assert record['gap']>-1.e-5
    return record,pd.concat(rows,ignore_index=True) if details else None
def variants(r,m,k,quick):
    yield 'base'
    if quick or m==1 or k=='old':return
    yield 'cluster'
    if hip.mission(r.HIP).version!='Hip1':yield 'hip1'
    if r.source_id in ast.PRIOR:yield 'perspective'
    if r.HD==190248:yield 'omit'
    if r.HD==113337:yield 'nojerk'
    if r.HD in ground().HD.values:
        yield 'slope'
        if r.source_id in space().source_id.values:yield 'both'
    if k=='raw':yield 'offset'
def main(quick=False):
    rows=[];detail=[]
    for label,r in labels().items():
        if quick and r.label not in ['Tau Ceti','HIP 112724','HIP 68895','HIP 83000','HD 128198','HD 33564','HD 113337']:continue
        s=visits(r.source_id,r.HIP,'frozen')
        for m in range(1 if quick else 2):
            for k in ast.MODELS if (ast.eligible(s) or s.sid in ast.PRIOR) else ['raw']:
                for variant in variants(r,m,k,quick):
                    blocks=prepare(r,m,k,variant)
                    rich=variant=='base'
                    row,ts=fixedorbit(r,blocks,rich)
                    rec=dict(label=label,source_id=s.sid,method=ast.st.METHODS[m],model=k,variant=variant,
                              extrapolated=k!='raw' and not ast.eligible(s),hipversion=hip.mission(r.HIP,'Hip1' if variant=='hip1' else 'primary').version,
                              blocks=''.join(a.key for a in blocks))
                    rows.append(dict(**rec,**row))
                    if rich:
                        detail.append(ts.assign(**rec))
                        if m==0:print(label,k,np.round([row[x] for x in ['fixed_gain','scale','scaled_gain','common_gain','alpha_mas','inc','K','gap']],3),row['psd_check'])
    if not quick:
        z=save('joint_fixed',rows,15)
        save('joint_points',pd.concat(detail,ignore_index=True),17)
        print('fixed fits',len(z),'stationarity max',z.stationary.max(),'PSD',z.psd_check.sum(),'multistart repeats min',z.repeats.min())
if __name__=='__main__':main('--quick' in sys.argv)

