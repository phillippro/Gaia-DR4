"""Paired evidence ratios, posterior positions and per-night support.
All five hypotheses use the same map, time coverage and error model.
The angular uniform component is a conditional robustness diagnostic.
"""
from map_fit import *
from ratio import EDGES,ratio,drop,insert
from scipy.stats import qmc
import time
def describe(z,k,x):
    for s,v in zip(('05','16','50','84','95'),np.percentile(x,[5,16,50,84,95])):z[k+s]=v
def analysis(key,which,rep,n=16384,alternative=None):
    k,nights=setup(key);g=folder(key,which)
    if alternative is None:
        d=config_map(key,which,rep%3);m=Model(k,data=d)
    else:
        m,g,suffix=alternative;d=m.d
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None;lib.set_hill(m.ptr,.4)
    rng=np.random.default_rng(144723+rep)
    summary=[];probs=[];edges=[];cube={};t0=time.time()
    for j,h in enumerate(HOSTS):
        path,r=list(list_results(k,j,[g]))[rep]
        if alternative is None:assert int(r['task'])==5*rep+j
        else:assert (int(r['seed'])//100000)%10==rep
        with np.load(path) as f:
            w=probability(f['lw']);ix=resamp(w,n,rng)
            u=f['u'][ix];p=Posterior(m,h,r['scale'],chart=f['chart'])
            keep=(f['logwt']-logsumexp(f['logwt']))>-70.
            L,x=p.batch(u,True);v=f['meta'][ix]
            np.testing.assert_allclose(x,f['x'][ix],atol=2.e-6)
            np.testing.assert_allclose(L,f['logl'][keep][ix],atol=2.e-6,rtol=1.e-10)
        cube[j]=(p,u,L,r['logz'])
        base=dict(key=key,hd=k,case=which,rep=rep,j=j)
        row=dict(**base,seed=r['seed'],ncall=r['ncall'],n=n,ess=ess(w),logz=r['logz'],err=r['err'],wall=r['elapsed_s'])
        s=x[:,p.q:];describe(row,'noise',s[:,0]);describe(row,'annual',s[:,4])
        for name,o in [('MB',5),('MA',4),('MC',6),('wide_a',0),('wide_e',1)]:
            describe(row,name,v[:,o])
        for i,t in enumerate(h):
            vals=orbit_values(x,v,h,m.nw,i)
            for item in ('p','m','alpha','K','e','i'):describe(row,t+str(i)+'_'+item,vals[item])
            row[t+str(i)+'_p470']=np.mean((vals['p']>470)&(vals['p']<540))
            row[t+str(i)+'_p277']=np.mean((vals['p']>268)&(vals['p']<288))
            row[t+str(i)+'_m1']=np.mean(vals['m']>=1.)
        summary.append(row)
        raw=np.stack([m.predict(a[:p.q],h)[0][:2*m.ni].reshape(-1,2) for a in x[:4096]])
        for n0,i in zip(nights,d['surfaces']):
            assert int(n0[:5])==int(d['ti'][i])
            slot=m.slots[m.cam[i]];b=s[:len(raw)]
            offset=b[:,4,None]*b[:,6+m.nj+2*slot:8+m.nj+2*slot]
            pos=raw[:,i]+offset
            a=d['surfaces'][i][1]
            pred=np.array([lib.field_at(m.ptr,i,e,t,sig) for (e,t),sig in zip(pos,b[:,0])])
            bad=a[-1]*np.exp(-pred)
            assert min(bad)>=0 and max(bad)<1.000001
            u0=dict(**base,night=n0,mjd=d['ti'][i],bad=a[-1],p_outlier=bad.mean(),p_off=(bad>.99).mean(),
                    logpredictive=-logsumexp(-pred)+np.log(len(pred)),ess_leave=ess(np.exp(-pred)))
            for k0,y0 in [('E',raw[:,i,0]),('N',raw[:,i,1]),('calE',pos[:,0]),('calN',pos[:,1]),('logp',pred)]:
                describe(u0,k0,y0)
            probs.append(u0)
        print(key,which,rep,j,r['logz'],time.time()-t0,flush=True)
    for lo,hi,pos in EDGES:
        a,u,f,z1=cube[lo];b,v,t,z2=cube[hi]
        extra=qmc.Sobol(7,scramble=True,seed=rng).random_base2(int(np.log2(n)))
        plus=b.batch(insert(u,extra,pos,a.n))-f
        minus=t-a.batch(drop(v,pos,a.n))
        if hi==4:minus=np.r_[minus,t-a.batch(drop(v,0,a.n))]
        value,over=ratio(plus,minus)
        chunks=[ratio(s,r0)[0] for s,r0 in zip(np.array_split(plus,8),np.array_split(minus,8))]
        edges.append(dict(key=key,case=which,hd=k,rep=rep,small=lo,large=hi,n=n,nested=z2-z1,bridge=value,
                         overlap=over,split_error=np.std(chunks,ddof=1)/np.sqrt(8.)))
    for name0,t in [('post',summary),('fields',probs),('odds',edges)]:
        if alternative is None:write('smap_'+name0+'_'+key+'_'+which+'_'+str(rep),t)
        else:
            for row in t:row['mode']=suffix
            write('compress_'+name0+'_'+key+'_'+which+'_'+suffix+'_'+str(rep),t)
    print(key,which,rep,[v['bridge'] for v in edges],time.time()-t0,flush=True)
if __name__=='__main__':analysis(sys.argv[1],sys.argv[2],int(os.environ['SLURM_ARRAY_TASK_ID']))
