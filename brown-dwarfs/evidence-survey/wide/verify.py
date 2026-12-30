"""Independent, unprojected dense covariance and Kepler solver for all three pairs."""
from wide import *
from check import orbit
from scipy.linalg import block_diag,cholesky,solve_triangular
def direct(m,x):
    h=m.pack(x);p0=parallax(m.n);T=[];f=[];y=[];V=[];meta=np.zeros(17)
    for i,b in enumerate(m.dat):
        t=b['t'];k=b['k'];v=b['y'].copy();pf=b['pf'].copy()
        V.append(b['d']+b['g']*h[i]**2)
        T.append(b['x'])
        for g in m.slots:
            if k!=4 and g!=k%2:continue
            p=h[6+8*g:14+8*g]
            X,F,K,rv,axis=orbit(t,p)
            meta[9+g]=p[6]*p[7]*MJ;meta[11+g]=F;meta[13+g]=K
            if k in (2,3):v-=rv;continue
            F2=np.array([F,F])
            if g:
                if h[22]:
                    flux=p[7]**h[22:];F2-=axis*flux/(1.+flux)
                meta[15:]=F2
            z=(b['u']*X[0]+b['v']*X[1])*F2[int(k==4)]
            if not g and k==4:z=-z
            v-=p0*z;pf+=z
        f.append(pf);y.append(v)
    J=block_diag(*V)
    B=np.column_stack((np.concatenate(f),block_diag(*T)))
    L=cholesky(J,lower=True)
    W=solve_triangular(L,B,lower=True);a=solve_triangular(L,np.concatenate(y),lower=True)
    N=W.T@W;l=np.linalg.solve(N,W.T@a)
    r=(a-W@l)**2;pos=0
    for i,b in enumerate(y):
        meta[i+3]=r[pos:pos+len(b)].sum();pos+=len(b)
    meta[:3]=[l[0]+p0,np.sqrt(np.linalg.inv(N)[0,0]),sum(r)]
    meta[[11,12,15,16]]*=meta[0]
    z=-np.log(L.diagonal()).sum()-.5*(np.linalg.slogdet(N)[1]+r.sum()+(len(a)-len(l))*np.log(TAU))
    return z,meta
def run():
    rng=np.random.default_rng(1627042);rows=[]
    for n in systems:
        for case in list(LONG) if '--long' in sys.argv else ['full','gaia','noB','strict','red','peaks','scan','primary','supplement','broad','light','linear','flux']+(['hip'] if n=='g1048' else []):
            for j in range(8):
                obj=Model(n,case,j);stats=[]
                for k in range(5):
                    x=obj.transform(rng.random(obj.dim));v,y=direct(obj,x)
                    z,m=obj.result(x);diff=max(abs(y-m).max(),abs(z-v));rel=diff/(1.+abs(z))
                    assert np.isfinite(diff) and rel<5e-8 and diff<.0003,(n,case,j,k,z,v,diff,y,m)
                    stats.append((diff,rel))
                rows.append(dict(pair=n,case=case,model=j,dim=obj.dim,n=len(stats),maxdiff=max(s[0] for s in stats),maxrel=max(s[1] for s in stats)))
            print(n,case,max(a['maxdiff'] for a in rows),max(a['maxrel'] for a in rows),flush=True)
    save(W/('checks_long.csv' if '--long' in sys.argv else 'checks_hip.csv' if '--hip' in sys.argv else 'checks.csv'),rows)
if __name__=='__main__':run()
