"""Gaia cross-component covariances. The individual marginal noise laws are unchanged."""
import numpy as np,ctypes as ct,os
from pathlib import Path
from functools import lru_cache
TAGS=('paired','shared','instrument','pairedStrict','paired32','standard32','pairedNo')
@lru_cache(None)
def call():
    z=ct.CDLL(os.environ.get('BD_PAIRED',str(Path(__file__).resolve().parents[1]/'lib'/'paired.so')))
    z.mul_ell.argtypes=[ct.c_void_p]*3;z.mul_ell.restype=ct.c_double
    return z.mul_ell
def make(dat,sys,tag,quad):
    from projected import groups
    blocks=[]
    for k,g in enumerate(dat[:2]):
        t,u,v=g['t'],g['u'],g['v'];theta=np.arctan2(u,v)
        step=((.025,.08) if sys=='j1559' else (.045,.055))[k]
        Z=np.column_stack([.025*g['pf']]+[step*f(i*theta) for i in [3,5] for f in [np.cos,np.sin]])
        cov=g['V']-Z@Z.T;sig=np.sqrt(np.diag(cov))
        assert np.max(abs(cov-np.diag(sig**2)))<1.e-10
        blocks.append(np.column_stack([np.full(len(t),k),t,u,v,sig,g['y'],g['acc'],g['pf'],g['X'],Z,t*0,t*0]))
    raw=np.vstack(blocks);q=groups(raw[:,1]);assert raw.shape[1]==20
    for k in (0,1):
        ix=raw[:,0]==k
        assert len(set(q[ix]))==len(set(groups(raw[ix,1])))
    matched=abs(blocks[0][:,None,1]-blocks[1][:,1])<5./86400.
    assert max(matched.sum(0))<=1 and max(matched.sum(1))<=1
    h=np.unique(q)
    pieces=[raw[q==i] for i in h];assert max(map(len,pieces))<=32
    return [np.array([sum(g['ld'] for g in dat[2:]),len(dat),0,int(quad)+10,len(h)])]+[
        np.r_[len(p),p.ravel()] for p in pieces]+[g['ws'] for g in dat[2:]]
def setup(m,quad):
    r=make(m.dat,m.sys,m.tag,quad)
    r[0][2]=len(m.rv)
    return np.concatenate(r+[np.r_[len(q),q.ravel()] for q in m.rv])
def addparam(m,add):
    tag=m.tag
    if tag in ('paired','shared','pairedStrict','paired32'):add(15,'rhoJ',-.85,.85)
    if tag in ('instrument','shared'):add(12,'rhoCCD',-.85,.85)
def Vab(m,p):
    from projected import groups
    a,b=m.dat[:2]
    g=groups(np.r_[a['t'],b['t']]);na=len(a['t'])
    together=g[:na,None]==g[na:][None,:]
    match=abs(a['t'][:,None]-b['t'][None,:])<5./86400.
    s=[]
    for k,d in enumerate([a,b]):
        step=((.025,.08) if m.sys=='j1559' else (.045,.055))[k]
        s.append(np.sqrt(d['V'].diagonal()-2*step**2-(.025*d['pf'])**2))
    return p[15]*p[0]*p[1]*(.3*together+.7*match)+p[12]*np.outer(*s)*match

