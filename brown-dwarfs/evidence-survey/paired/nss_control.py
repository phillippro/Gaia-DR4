"""Broad discovery-period controls for three NSS ephemerides.

Separate circular scan of 1.5 to 1,000 d in a normalized projection. The
published eccentric templates enter only as descriptions and are not added to
the discovery search. Alternate trends and scan-angle harmonics are held fixed
within each test. The main search on 10 to 300 d uses both tracks together.
"""
from geometry import *
import catalogue
from scipy.stats import spearmanr
def statistic(Q,Y):
    m=len(Q)
    z=Y@Q.reshape(-1,Q.shape[2]).T
    G=z.reshape(len(Y),m,-1)
    return np.einsum('ijk,ijk->ij',G,G)/np.sum(Y*Y,axis=1)[:,None]
def peaks(Q,Y,m=64):
    return np.concatenate([np.max(statistic(Q,Y[k:k+m]),axis=1) for k in range(0,len(Y),m)])
def extract(key,b,c,angle,degree,n):
    r=NSS[key];sid=SYSTEMS[key][b.lower()+'_id'];seed=zlib.crc32((key+b+c+str(angle)+str(degree)).encode())
    q=[row for row in read(D/(key+'.csv')) if row['body']==b and row['mode']==c]
    x=np.array([qrow(z,'t','u','v','y','pf','colour','scaled','g_mag','rp_mag','n','chi') for z in q])
    t,u,v,y,pf,col,s,G,rp,ccd,chi=x.T
    X=np.c_[columns(key,int(b=='B'),t,u,v,pf,col,degree,False,angle),pf]
    P=float(r['period']);S=np.hypot(s,.2);j=jitter(X,y,S);sf=np.hypot(S,j)
    H=null_space((X/sf[:,None]).T).T/sf[None,:]
    d=H@y;norm=d@d
    residue=sf**2*(H.T@d)
    assert np.max(abs(H@X))<1.e-7 and abs(norm-adjust(X/sf[:,None],y/sf))<1.e-6
    freq=np.linspace(.001,1./1.5,1+int(np.ceil((1./1.5-.001)*np.ptp(t)*6)))
    # Include the published period exactly in the nominal grid, at negligible
    # cost. Results are empirical ranking diagnostics for catalogue objects.
    freq=np.unique(np.r_[freq,1./P]);period=1./freq
    Q=compile_mat(spectral(t,u,v,freq),H)
    obs=statistic(Q,d[None])[0]
    i=obs.argmax();k=np.argmin(abs(period-P))
    base=dict(key=key,body=b,id=sid,catalog_body=r['body'],mode=c,degree=degree,angle=int(angle),nobs=len(y),ndof=len(d),ngrid=len(freq),seed=seed,
        s=j,chi=norm,P=P,best=period[i],peak=obs[i],atP=obs[k],ratio=obs[k]/obs[i],rank=np.sum(obs>=obs[k]))
    e0,W=catalogue.ref(r,t);m=np.c_[u*e0[:,0],u*e0[:,1],v*e0[:,0],v*e0[:,1]]
    A=H@m;beta=np.linalg.lstsq(A,d,rcond=None)[0];z=d-A@beta
    fixed=A@W.ravel()*(1 if b==r['body'] else -1)
    base.update(ecc_gain=1.-z@z/norm,fixed_gain=1.-np.sum((d-fixed)**2)/norm,
               ecc_axis=np.linalg.svd(beta.reshape(2,2),compute_uv=False)[0])
    def rankcorr(g,v):
        z=np.isfinite(g+v)
        if z.sum()<11 or np.ptp(g[z])==0.:return np.nan
        return spearmanr(g[z],v[z])[0]
    for tag,g in [('G',G),('RP',rp),('counts',ccd),('chi',chi)]:
        base['rho_'+tag]=rankcorr(g,residue)
        base['mag_'+tag]=rankcorr(g,np.abs(residue))
    clock=np.arctan2(u,v)
    for label,h in [('G',G),('RP',rp)]:
        use=np.isfinite(h);base['n_'+label]=int(use.sum())
        if use.sum()<14:continue
        # First allow two photometric scan-angle harmonics, then add a
        # single sinusoid at P or P/2. These comparisons are descriptive.
        C=np.c_[np.ones(len(t)),np.cos(2*clock),np.sin(2*clock),np.cos(4*clock),np.sin(4*clock)]
        q0=adjust(C[use],h[use])
        for harm in [1,2]:
            phase=T*harm*t/P
            q1=adjust(np.c_[C,np.cos(phase),np.sin(phase)][use],h[use])
            base['frac_'+label+str(harm)]=1.-q1/q0
    # Check the new frequency projection against ordinary weighted
    # regression, including a different frequency near each edge.
    delta=[]
    for j in (k,i,len(freq)-1,2):
        M=np.c_[X,spectral(t,u,v,freq[[j]])[0]]
        rss=adjust(M/sf[:,None],y/sf)
        delta.append(abs(1-rss/norm-obs[j]))
    base['direct']=max(delta);assert max(delta)<1.e-6
    rng=np.random.default_rng(seed);res=[]
    # Small sign groups retain nearby scan correlations. All discovery
    # p-values compare the target peak with maxima across the entire grid.
    for label in ['normal','block3']:
        p=[]
        g=bits(t,3.)
        for j in range(0,n,80):
            num=min(80,n-j)
            if label=='normal':V=rng.normal(size=(num,len(d)))
            else:
                sgn=2.*rng.integers(0,2,(num,g.max()+1))-1.
                V=(sgn[:,g]*residue)@H.T
            p.extend(peaks(Q,V,80))
        p=np.asarray(p)
        res.append(dict(**base,law=label,n=n,groups=g.max()+1,global_peak=rate(p,obs[i]),
            global_P=rate(p,obs[k]),q99=np.quantile(p,.99),q90=np.quantile(p,.9)))
    print(key,b,c,angle,degree,round(P,5),round(period[i],5),*[round(x['global_P'],5) for x in res],flush=True)
    return res
def run(i,n):
    k,b= [(k,b) for k in NSS for b in 'AB'][i]
    R.mkdir(exist_ok=True)
    cases=[('standard',False,2),('standard',True,2)]
    if b==NSS[k]['body']:cases += [('standard',False,3),('strict',False,2),('all',False,2)]
    rows=[]
    for c,angle,d in cases:rows+=extract(k,b,c,angle,d,n)
    write(R/('nss_control_%s_%s.csv'%(k,b)),rows)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))

