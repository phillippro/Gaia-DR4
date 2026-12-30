"""Explicitly stratified forecasts across two posterior period intervals.

There can be only a few alias draws in the main observation bank when
the posterior probability is small. Conditional experiments use their own
samples. They do not enter the unconditional model comparisons.
"""
from union_future import *
from score_correlated import covariance
def produce(v,rep,size=2304):
    label=v.replace('seg','union')
    time,xy=epochs(v);t,b,x,C=field(v);d,dates,z,sig=testdata(v)
    d8=np.r_[d[0],t[-6:]],np.r_[d[1],b[-6:]],x,C
    rng=np.random.default_rng(780995+rep*8289+sum(map(ord,label)))
    sources=[]
    for l,k in enumerate(names):
        for j in [2,3]:
            tag,p,ln,u=entries(v,rep,j,k,d,z,sig)
            with np.load(F/(tag+'.npz')) as f:
                P=f['y'][:,list(f['fields']).index('Pb')]
            sources.append((k,l,j,tag,p,ln,u,P))
    results=[];out={}
    for prefix,start,stop in [('peak',150.,200.),('alias',104.,123.)]:
        rows=[]
        for k,l,j,tag,w,L,lnew,P in sources:
            w=w*((P>start)&(P<stop));s=w.sum()
            if s<1.e-16:continue
            rows.append((k,l,j,tag,w/s,L+np.log(s),lnew))
        logs=np.array([a[-2] for a in rows]);lnz=logsumexp(logs)
        weights=np.exp(logs-lnz)
        counts=np.diff(np.r_[0,np.floor(weights.cumsum()*size+rng.random()).astype(int)])
        assert counts.sum()==size
        params=[]
        for (k,l,j,tag,w,L,lnew),n,p in zip(rows,counts,weights):
            if not n:continue
            # A systematic resample within each stratum preserves small modes.
            ix=np.searchsorted(w.cumsum(),(np.arange(n)+rng.random())/n)
            with np.load(F/(tag+'.npz')) as f:
                par=dict(zip(f['fields'],f['y'][ix].T));pars=f['x'][ix]
            a,er,di=compute(v,k,1,d8,par)
            ans,delta=condition(a,z,sig,lnew[ix])
            sky,A,O,ep=predict(j,par,pars,d8[0][0],time,xy)
            ans.update(law=np.full(n,l),model=np.full(n,j),sky=np.diff(sky,axis=1)[:,0],mass=par['ms'],alpha=par['alphaB'])
            params.append(ans)
            results.append(dict(data=label,period=prefix,rep=rep,law=k,j=j,draws=n,weight=p,source_ess=1./(w@w),
                     error=max(di,er,ep,delta),lnZ=L,group_lnz=lnz-np.log(14.)))
        out['z'+prefix]=lnz-np.log(14.)
        for key in params[0]:
            a=np.concatenate([r[key] for r in params])
            if key=='cov':
                T=np.linalg.cholesky(a);ii,jj=np.tril_indices(6)
                out['lower'+prefix]=T[:,ii,jj].astype('f4')
            else:out[key+prefix]=a.astype('f4')
        print(label,rep,prefix,lnz,max(r['error'] for r in results),flush=True)
    base='periods_'+label+'_'+str(rep)
    np.savez_compressed(D/(base+'.npz'),t=t[-6:],**out)
    save(base+'.csv',results)
def pack(v,label,reps):
    out=[]
    for rep in reps:
        with np.load(D/('periods_%s_%d.npz'%(v,rep))) as f:
            a={k:np.asarray(f[k+label],float) for k in ('P','K','mean','mass','alpha','sky','model','orbit')}
            a.update(cov=covariance(f,label),z=float(f['z'+label]))
            out.append(a)
    z=np.array([a['z'] for a in out]);w=z-logsumexp(z)
    q={k:np.concatenate([p[k] for p in out]) for k in out[0] if k!='z'}
    q['lw']=np.concatenate([np.full(len(a['P']),s-np.log(len(a['P']))) for a,s in zip(out,w)])
    q['Z']=logsumexp(z)-np.log(len(z))
    return q
if __name__=='__main__':
    v=sys.argv[1].split(',');i=int(sys.argv[2]);produce(v[i%len(v)],i//len(v))
