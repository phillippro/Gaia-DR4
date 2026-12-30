"""Resolve motion and line-shape variations that may depend on line class.
The segments have arbitrary zero points. The local contrast test eliminates
each segment's common velocity and shape coefficients on every visit.
"""
import numpy as np,sys
import line_colors as lc
import color_motion as cm
import clock_fit as cl
import profile_merge as pm
from spline_fit import solve,operator
from scipy.stats import chi2,f
from scipy.linalg import helmert
bg=lc.bg
OUT=lc.OUT/'flex'
KEYS=lc.KEYS+['evenT','oddT','evenD','oddD','evenL','oddL','ampT','ampD','ampL','BTdiff','even35','odd35','even20','odd20']
OPTIONS={'base':[0,1,2,3,4,5,6],'local':list(range(9)),
         'thermal':list(range(9))+[13],'skew':list(range(13)),
         'shape':list(range(16)),'strength':list(range(7))+[13,14,15],
         'temperature':list(range(7))+[16],'scale35':list(range(5))+[17,18],
         'scale20':list(range(5))+[19,20],
         'multiple':list(range(7))+[17,18,19,20],'all':list(range(len(KEYS)))}
def matrix(origin,u,v):
    s,_=lc.make_labels(u,v,'base')
    def basis(m,t,j):
        x=t+origin-m['shiftgrid']
        T,D,L,I=s(x).T
        z=lc.directions(m,t,j)
        common=z[:,0];E,O=z[:,5:].T
        k,b,_=operator(t,m['step'],len(m['spectrum']))
        surface=m['amp'][j]*np.einsum('ij,ij->i',b,m['spectrum'][k])
        diff=-s(x,1)[:,3]*m['amp'][j]*10.
        return np.c_[common,common*T,common*D,common*L,m['amp'][j]*I,E,O,
                     E*T,O*T,E*D,O*D,E*L,O*L,surface*T,surface*D,surface*L,diff,z[:,1:5]]
    return basis
def part(h):
    OUT.mkdir(parents=True,exist_ok=True)
    g,origin,meta,y,u=lc.raw(h)
    v,r=lc.register(y,origin)
    fn=matrix(origin,u,v)
    vals,s=lc.profile_block(h,g,meta,y,basis=fn,keys=KEYS)
    n=len(vals['contrast'])*len(lc.KEYS)
    with np.load(lc.OUT/f'base_{h:02d}.npz') as z:
        for k in ('info','response'):
            np.testing.assert_allclose(vals[k][:n,:n],z[k],atol=1.e-7)
        np.testing.assert_allclose(vals['rhs'][:n],z['rhs'],atol=1.e-7)
    np.savez_compressed(OUT/f'flex_{h:02d}.npz',**vals)
    bg.save(OUT/f'check_{h:02d}.csv',[s])
    print(s,flush=True)
def capture():
    p=[]
    for h in lc.eligible():
        with np.load(OUT/f'flex_{h:02d}.npz') as z:p.append((h,dict(z)))
    return p
def subset(P,y,R,cols,n):
    idx=np.concatenate([np.arange(n*i,n*(i+1))for i in cols])
    return P[np.ix_(idx,idx)],y[idx],R[idx]
def local(data,T,Q,cols,phase=(1,2,3)):
    # Profile arbitrary nightly translations on each segment. Any
    # calibration covariance on those columns drops out, even if shared.
    n=len(Q)
    r=n*len(phase)
    P=np.zeros((r,r));b=np.zeros(r);R=np.zeros((r,n*len(KEYS)))
    direct=[]
    for k,d in data:
        u=d['contrast'];z=len(u)
        q=pm.proj(d['ix'],u,z,T,Q)
        A,s,B=subset(d['info'],d['rhs'],d['response'],cols,z)
        j=[cols.index(i)for i in phase]
        ii=np.concatenate([np.arange(z*i,z*(i+1))for i in j])
        rest=np.setdiff1d(np.arange(len(A)),ii)
        J=A[ii][:,rest]@pm.inverse(A[rest][:,rest])
        W=np.eye(len(A))[ii];W[:,rest]=-J
        L=W@A[:,ii]
        delta=abs(W@A[:,rest]).max()
        assert delta<1.e-5,delta
        X=np.kron(np.eye(len(phase)),q)
        H=X.T@W
        P+=X.T@L@X;b+=H@s;R+=H@B@np.kron(np.eye(len(KEYS)),q)
        L=pm.symmetric(L);C=pm.inverse(L)
        direct.append((k,q,C,C@(W@s)))
    return pm.symmetric(P),b,R,direct
def measure(P,y,R,indices,Q,H,kind,hold=False):
    # Work in native km/s and intensity units, scaling only the outputs.
    G=pm.inverse(P);c=G@y
    u=len(Q);I=np.eye(len(Q[0]))
    keep=np.ones(len(I),bool)
    if hold:keep[hold]=False
    K=helmert(sum(keep))@I[keep]
    j=np.kron(np.eye(len(indices)),K@Q.T)
    W=j@G@j.T;v=j@c
    B=j@G@R
    X=K@H[:,None]
    A=np.kron(np.eye(len(indices)),X)
    scale=np.array([.01 if a in [4,13,14,15] else 1. for a in indices])*1000.
    m,C,D,score,res=cm.gls(A,v,W)
    r0=dict(n=len(K)+1,terms=len(indices),condition=np.linalg.cond(P),
         identity=abs(G@P-np.eye(len(P))).max(),chi=res,df=len(v)-len(m))
    assert r0['identity']<1.e-5
    j3=[indices.index(a)for a in [1,2,3]]
    rows=np.concatenate([np.arange(jj*len(K),(jj+1)*len(K))for jj in j3])
    p,S,op,z,r=cm.gls(np.kron(np.eye(3),X),v[rows],W[rows][:,rows])
    df=len(rows)-3
    L=op@B[rows]@np.kron(np.eye(len(KEYS)),Q@H[:,None])
    r0.update(temperature=p[0]*1.e3,temperature_sd=S[0,0]**.5*1.e3,
       strength=p[1]*1.e3,strength_sd=S[1,1]**.5*1.e3,
       wavelength=p[2]*1.e3,wavelength_sd=S[2,2]**.5*1.e3,
       z=p[0]/np.sqrt(S[0,0]),p=chi2.sf(z,3),red=r/df,Fp=f.sf(z/3./(r/df),3,df),
       transfer_T=L[0,1],leak_common=L[0,0],leak_odd=L[0,6],leak_oddT=L[0,8])
    for m,a in enumerate(indices):
        e=slice(m*len(K),(m+1)*len(K))
        g,b,_,gain,chi=cm.gls(X,v[e],W[e,e])
        s=KEYS[a]
        r0.update({s+'_free':g[0]*scale[m],s+'_unc':b[0,0]**.5*scale[m],s+'_resid':chi/(len(K)-1)})
    return r0
def merge():
    data=capture()
    T,Q,P,y,R=pm.combine_segments(data,keys=KEYS)
    n=len(Q)
    t=bg.col([bg.read(lc.D/'epochs.csv')[k] for k in T],'bjd')
    H=cl.template(t)[:,0]
    lows=np.where(np.min(abs(t[:,None]-cl.Y[np.array([1,2,11,12]),0]),axis=1)<.1)[0].tolist()
    assert len(lows)==4
    lines=[];seg=[];others=[]
    for name,cols in OPTIONS.items():
        p,b,r=subset(P,y,R,cols,n)
        U,c,V,d=local(data,T,Q,cols)
        for sub,dx in [('full',False),('no_low',lows)]:
            for label,a,x,s,keys in [('common',p,b,r,cols),('segment',U,c,V,[1,2,3])]:
                v=measure(a,x,s,keys,Q,H,label,dx)
                print(name,sub,label,*(round(v[k],4) for k in ['temperature','temperature_sd','z','p','red']),flush=True)
                if name=='base' and label=='common':
                    old=cm.analyze(dict(np.load(lc.OUT/'reference.npz')),sub)
                    for k in ('temperature','temperature_sd','strength','wavelength','p'):
                        assert abs(old[k]-v[k])<1.e-6
                lines.append(dict(fit=name,sample=sub,structure=label,**v))
        if name in ('base','thermal','shape','multiple','all'):
            for k,F,C,x in d:
                z=len(F)
                D=np.kron(np.eye(3),F@Q@H[:,None])
                m,M,_,h,g=cm.gls(D,x,C)
                c1=float(bg.read(lc.OUT/f'check_{k:02d}.csv')[0]['r'])
                seg.append(dict(fit=name,h=k,n=z+1,r=c1,slope=m[0]*1.e3,sd=M[0,0]**.5*1.e3,z=m[0]/np.sqrt(M[0,0]),
                        strength=m[1]*1.e3,wavelength=m[2]*1.e3,p=chi2.sf(h,3),red=g/(len(x)-3)))
    for file,tbl in [('motion',lines),('segments',seg)]:bg.save(OUT/(file+'.csv'),tbl)
if __name__=='__main__':
    if sys.argv[1]=='merge':merge()
    else:part(lc.eligible()[int(sys.argv[1])])

