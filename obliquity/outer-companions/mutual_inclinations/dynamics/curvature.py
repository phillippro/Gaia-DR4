"""Compare the two nearby examples with the full parent sample. No RV correction."""
from wide import *
from scipy.stats import fisher_exact, t as student
def one(x,h,s,seed):
    t,E,N,pf,y,sig,_=c.setup(x)
    mu=np.array([float(s['pmra']),float(s['pmdec'])]);mu/=np.linalg.norm(mu)
    v=np.column_stack([E,N]);rot=v@np.column_stack([mu,(-mu[1],mu[0])])
    phase=np.arctan2(E,N)
    X=np.column_stack([v,v*t[:,None],pf,np.sin(3*phase),np.cos(3*phase),.5*rot*t[:,None]**2])/sig[:,None]
    Y=y/sig;ids=np.r_[0,np.cumsum(np.diff(t)>1/365.25)]
    Q=c.basis(X[:,:-1])
    resid=c.project(Q,Y)
    b=c.project(Q,X[:,-1]);weight=b/(b@b)
    beta=weight@resid
    full=np.linalg.lstsq(X,Y,rcond=None)[0]
    assert abs(full[-1]-beta)<1.e-7
    e=Y-X@full
    df=len(Y)-len(full);sd=np.sqrt((e@e)/(df*(b@b)))
    pwhite=2*student.sf(abs(beta/sd),df)
    xv=resid*weight/np.sqrt(1.-np.sum(Q**2,axis=1))
    a=np.bincount(ids,weights=xv)
    rng=np.random.default_rng(seed)
    z=(rng.integers(0,2,size=(9999,len(a)),dtype=np.int8)*2-1)@a
    pblock=(1+np.sum(abs(z)>=abs(beta)))/10000.
    jk=[]
    for k in range(len(a)):
        keep=ids!=k
        jk.append(np.linalg.lstsq(X[keep],Y[keep],rcond=None)[0][-1])
    jk=np.array(jk); sej=np.sqrt((len(jk)-1)*np.var(jk))
    pj=2*student.sf(abs(beta/sej),len(jk)-1)
    return dict(host=h,abs_lambda=abs(float(s['lambda_deg'])),n_blocks=len(a),gaia_signal=int(s['nonannual']),
             alpha_perp=beta,block_sd=np.std(z),block_p=pblock,white_p=pwhite,
             jk_sd=sej,jk_p=pj,omit_min=min(jk),omit_max=max(jk),max_p=max(pblock,pwhite,pj))
def main():
    old=os.getcwd();os.chdir(EPOCH.parent);data=c.epochs();os.chdir(old)
    S=by(EPOCH/'gaia_hosts.csv');H=by(HERE/'host_limits.csv');out=[]
    for j,h in enumerate(H):
        s=S[h];r=one(data[s['source_id']],h,s,44201+j)
        assert r['gaia_signal']==int(H[h]['motion_flag'])
        out.append(r)
        if h in ['GJ 436','GJ 3090']: print(r,flush=True)
    p=np.array([r['max_p']for r in out])
    rank=np.argsort(p);q=np.minimum.accumulate((len(p)*p[rank]/np.arange(1,len(p)+1))[::-1])[::-1]
    for idx,qq in zip(rank,q):out[idx]['BH_q']=min(1.,qq)
    save('curvature.csv',out)
    rows=[]
    for k in ['block_p','max_p','BH_q']:
        for cut in [.01,.05]:
            for signal in [True,False]:
                sample=[r for r in out if signal or not r['gaia_signal']]
                a=[r for r in sample if r['abs_lambda']>30];b=[r for r in sample if r['abs_lambda']<=30]
                na=sum(r[k]<=cut for r in a);nb=sum(r[k]<=cut for r in b)
                f=fisher_exact([[na,len(a)-na],[nb,len(b)-nb]])[1]
                print(k,cut,signal,na,len(a),nb,len(b),round(f,4))
                rows.append(dict(stat=k,threshold=cut,include_prior_signals=int(signal),large_flags=na,large_N=len(a),
                      low_flags=nb,low_N=len(b),fisher_p=f))
    save('curvature_counts.csv',rows)
if __name__=='__main__':main()
