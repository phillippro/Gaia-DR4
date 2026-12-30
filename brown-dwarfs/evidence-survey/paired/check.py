"""Independent QR and covariance evaluation of the compiled joint likelihood."""
from likelihood import *
from scipy.linalg import solve_triangular
import sys
def orbit(t,p,e,f):
    m=T*((t/p+f+.5)%1.-.5);z=m.copy()
    for i in range(24):z-=(z-e*np.sin(z)-m)/(1-e*np.cos(z))
    assert np.max(abs(z-e*np.sin(z)-m))<1.e-11
    d=np.sqrt(1-e**2);v=T/p/(1-e*np.cos(z))
    return np.c_[np.cos(z)-e,d*np.sin(z)],np.c_[-np.sin(z)*v,d*np.cos(z)*v]
def matrix(o):
    P0,e,t,a,c,n,w=o
    return a*np.array([[np.cos(n),-np.sin(n)*c],[np.sin(n),np.cos(n)*c],[0.,np.sqrt(1-c*c)]])@np.array([[np.cos(w),-np.sin(w)],[np.sin(w),np.cos(w)]])
def displacement(t,p,model,k):
    if not model&(1<<k):return np.zeros((len(t),3)),np.zeros((len(t),3))
    v=p[14+7*k:21+7*k];z=matrix(v);x,y=orbit(t,*v[:3])
    return x@z.T,y@z.T
def design(h,p):
    t,e,n,y,s,pf,c,b,g,ln,f=h.data.T
    ab=b.astype(int);im=np.arange(len(t))>=h.ng
    pos=np.c_[e,n];year=t/Y
    da,_=displacement(t,p,h.model,0);db,_=displacement(t,p,h.model,1)
    dp=da[:,:2]*np.where(im,-1,1-ab)[:,None]+db[:,:2]*ab[:,None]
    v=g*np.sum(pos*dp,axis=1)
    A=np.zeros((len(t),h.K));A[:,0:2]=pos*(~im)[:,None]
    A[:,2:4]=A[:,:2]*(year*g)[:,None]
    A[:,4:6]=c[:,None]*np.c_[1-b,b]
    A[:,6]=pf*g+(0. if h.close else v)
    if h.close:
        xy,_=orbit(t,p[0]*Y,p[1],p[2])
        w=np.where(im,1,b-p[3]/(1.+p[3]))
    else:
        xy=np.c_[np.ones_like(t),year];w=b.copy()
        for j in (0,1):
            B=np.where(im,2*j-1,ab==j)*year**2/2.
            A[:,11+2*j:13+2*j]=pos*B[:,None]
            if h.K==19:A[:,15+2*j:17+2*j]=pos*(year*B/3.)[:,None]
    A[:,7:11]=(pos[:,:,None]*xy[:,None,:]*(w*g)[:,None,None]).reshape(-1,4)
    S=np.diag(s*s+(~im)*p[4+ab]**2)
    a=np.where(ln>0)[0];S[a,a-1]=S[a-1,a]=h.meta[4]
    y=y-(v if h.close else 0.)
    if h.K>11:
        from scipy.linalg import block_diag
        S=block_diag(S,np.diag(np.repeat(h.meta[5:5+(h.K-11)//2],2)**2))
        A=np.vstack((A,np.eye(h.K)[11:]));y=np.r_[y,np.zeros(h.K-11)]
    return A,y,S
def reference(h,p):
    K=h.K;A,y,S=design(h,p)
    # Extra proposal-width column, if used, does not enter the target covariance.
    g=S.copy()
    if h.law:g[:h.ng,:h.ng]+=np.diag(h.data[:h.ng,10]**2)
    L=np.linalg.cholesky(g);Z=solve_triangular(L,np.column_stack([A,y]),lower=True)
    M=Z[:,:K];d=Z[:,K]
    Q,R=np.linalg.qr(M,mode='reduced')
    sign=np.sign(np.diag(R));R*=sign[:,None];Q*=sign
    fit=solve_triangular(R,Q.T@d)
    chi=np.sum((d-M@fit)**2)
    G=-.5*((len(d)-K)*math.log(T)+chi)-np.log(np.diag(R)).sum()-np.log(np.diag(L)).sum()
    b=fit+solve_triangular(R,p[30:30+K])
    corr=0.
    if h.law:
        from scipy.stats import multivariate_t
        res=(y-A@b)[:h.ng];corr=.5*(h.ng*math.log(T)+np.sum((d-M@b)[:h.ng]**2))+np.log(np.diag(L)[:h.ng]).sum()
        j=0
        while j<h.ng:
            u=j+1+int(j+1<h.ng and h.data[j+1,9]>0)
            corr+=multivariate_t.logpdf(res[j:u],shape=S[j:u,j:u],df=4)
            j=u
    prior=0.;rv=0.
    if h.close:
        sv=np.linalg.svd(b[7:11].reshape(2,2),compute_uv=False)
        prior=math.log(3./(199.*np.log(h.meta[1]/h.meta[0])*T**2*sv[0]**2*(sv[0]**2-sv[1]**2)))+p[28]
    if len(h.rv):
        t,r,s,k=h.rv.T
        vel=displacement(t,p,h.model,0)[1][:,2]*KV
        for j in range(len(h.src)):
            v=(r-vel)[k==j];sig=np.hypot(s[k==j],p[49+j])
            w=sig**-2
            rv-=.5*(len(v)-1)*math.log(T)+np.log(sig).sum()+.5*math.log(w.sum())+.5*sum(w*(v-np.average(v,weights=w))**2)
    return chi,G,fit,b,prior,corr,rv,G+prior+corr+rv
def compare(keys,count=4):
    rows=[];rng=np.random.default_rng(120927)
    for key in keys:
        for j in (0,1,2,3):
            h=Likelihood(key,j);ok=0;mx=np.zeros(8)
            for i in range(4000):
                z=rng.uniform(.015,.985,h.dim)
                a,p,o=h.get(z)
                if a<-1.e80:continue
                vals=reference(h,p)
                diff=[np.max(abs(x-y)) for x,y in zip([o[0],o[1],o[10:10+h.K],o[30:30+h.K],o[8],o[49],o[9],a],vals)]
                assert np.max(diff)<5.e-5,(key,j,i,diff)
                mx=np.maximum(mx,diff);ok+=1
                if ok>=count:break
            assert ok==count,(key,j,ok)
            rows.append(dict(case=key,j=j,ng=h.ng,nmatch=int(sum(h.data[:,9])),ni=h.ni//2,nrv=len(h.rv),dim=h.dim,
                             count=ok,attempts=i+1,err=max(mx),**dict(zip('chi gaussian best draw prior corr rv full'.split(),mx))))
        print(key,'ok',max(r['err'] for r in rows[-4:]),flush=True)
    return rows
if __name__=='__main__':
    keys=sys.argv[1].split(',') if sys.argv[1]!='all' else list(SYSTEMS)+[k+'-t' for k in SYSTEMS]+['g203-rvs','g210-rvs','j1520-paper','j1707-gaia','hd89744-noRV','sips-arc']
    write(P/sys.argv[2],compare(keys,int(sys.argv[3])))
