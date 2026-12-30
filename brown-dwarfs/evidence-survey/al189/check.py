"""Independent, full dense marginal likelihood and Newton solution comparison."""
from model import *
from scipy.linalg import block_diag
def orbit(t,theta):
    P,e,phi,ci,O,w,M,q=theta
    mean=(phi+TAU*t/P)%TAU
    E=mean.copy()
    for i in range(22):E-=(E-e*np.sin(E)-mean)/(1.-e*np.cos(E))
    assert abs(E-e*np.sin(E)-mean).max()<2e-12
    def R(x):return np.array([[math.cos(x),-math.sin(x)],[math.sin(x),math.cos(x)]])
    U=R(O)@np.diag([1.,ci])@R(w)
    a=(M*(1+q)*(P/YEAR)**2)**(1/3)
    F=a*q/(1.+q)
    speed=KV*TAU/P*F*np.sqrt((1-ci**2)/(1-e**2))
    X=U@np.vstack([np.cos(E)-e,np.sin(E)*math.sqrt(1-e*e)])
    nu=np.arctan2(np.sin(E)*np.sqrt(1.-e*e),np.cos(E)-e)
    rv=speed*(np.cos(w+nu)+e*np.cos(w))
    return X,F,speed,rv,a
def dense(obj,x):
    p=obj.pack(x)
    f=[];u=[];d=[];h=[];meta=np.zeros(14)
    for k,b in enumerate(obj.dat):
        d.append(b['d']+p[k]**2*b['g'])
        a=int(k==1);t=p[3+8*a:11+8*a]
        u.append(b['x']);y=b['y'];pf=b['pf']
        if t[0]>0.:
            X,F,K,rv,axis=orbit(b['t'],t)
            meta[6+a]=t[6]*t[7]*MJ;meta[8+a]=F;meta[10+a]=K
            if k==2:y=y-rv
            else:
                amps=np.array([F,F])
                if k==1:
                    if p[19]>0:
                        fl=t[7]**p[19:];amps=amps-axis*fl/(1+fl)
                    meta[12:14]=amps
                motion=amps[b['ir'].astype(int)]*(X[0]*b['u']+X[1]*b['v'])
                y=y-PI*motion;pf=pf+motion
        f.append(y);h.append(pf)
    V=block_diag(*d)
    X=np.column_stack([np.concatenate(h),block_diag(*u)])
    y=np.concatenate(f);L=cholesky(V,lower=True)
    A=solve_triangular(L,X,lower=True);r=solve_triangular(L,y,lower=True)
    B=np.linalg.inv(A.T@A);m=B@(A.T@r)
    val=(r-A@m)**2
    pos=0
    for k,z in enumerate(f):
        meta[k+3]=val[pos:pos+len(z)].sum()
        pos+=len(z)
    meta[0:3]=[PI+m[0],np.sqrt(B[0,0]),val.sum()]
    meta[[8,9,12,13]]*=meta[0]
    z=-np.log(L.diagonal()).sum()+.5*(np.linalg.slogdet(B)[1]-val.sum()-(len(y)-len(m))*np.log(TAU))
    return z,meta
def main():
    import sys
    extra='--more' in sys.argv
    rng=np.random.default_rng(190552);out=[]
    for tag in TAGS[26:] if extra else ('base','gaia','strict','flux','correl','red','year','paw','IRfloat','bright','old','wide','rvfree','all','plus','short','scan','fast'):
        for i in range(8):
            obj=Model(tag,i);err=[]
            for k in range(8):
                x=obj.transform(rng.random(obj.dim))
                z,m=dense(obj,x);v,n=obj.result(x)
                diff=max(abs(z-v),max(abs(n-m)))
                rel=diff/(1+abs(z))
                assert np.isfinite(diff) and rel<2.e-8 and diff<.00020,(tag,i,z,v,diff,n,m)
                err.append((diff,rel))
            out.append(dict(tag=tag,j=i,n=len(err),dim=obj.dim,
                maxdiff=max(r[0] for r in err),maxrel=max(r[1] for r in err)))
        print(tag,max(r['maxdiff'] for r in out),max(r['maxrel'] for r in out),flush=True)
    save(P/('checks_stress.csv' if extra else 'checks.csv'),out)
if __name__=='__main__':main()
