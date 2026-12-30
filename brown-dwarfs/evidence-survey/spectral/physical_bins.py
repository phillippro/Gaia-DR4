"""Localize the CD-35 2722 B mass-fraction comparison in period and q.

The F family samples log P and log q independently. Conditioning on
rectangular subdomains with known prior volume requires no new factors in
the null integral. Report sparse bins as unresolved. Never turn empty
posterior bins into infinite evidence against the model.
"""
from secondary_summary import *
def coverage(tag):
    a=[10.,60.,120.,150.,200.,400.,800.]
    b=[.001,.003,.01,.02,.03,.05,1./11.]
    for label,x,y in [('grid',a,b),('mass',[a[0],a[-1]],b),('period',a,[b[0],b[-1]]),('all',[a[0],a[-1]],[b[0],b[-1]])]:
        for l,h in zip(x,x[1:]):
            for r,s in zip(y,y[1:]):
                v=np.log(h/l)*np.log(s/r)/(np.log(80.)*np.log(1000./11.))
                yield label,l,h,r,s,v
    for l,h in [(10.,800.),(150.,200.),(164.,178.),(104.,123.)]:
        for r,s in [(.001,1./11.),(.015,1./11.),(.01,1./11.),(.02,.06),(.03,1./11.),(.05,1./11.)]:
            yield 'selected',l,h,r,s,np.log(h/l)*np.log(s/r)/(np.log(80.)*np.log(1000./11.))
def summarize(tag):
    model=tag+'F'
    rows=[]
    for f in sorted(H.glob('additional_[!p]*.csv')):
        rows.extend(r for r in csv.DictReader(f.open()) if r['case']==model and r['law']=='mix')
    a,=[r for r in rows if r['rep']=='mix']
    nr=int(a['live_reps'])
    assert nr==2
    inds=[(r,j,k) for r in range(nr) for j in [2,3] for k in names]
    data=[entry(model,k,j,r) for r,j,k in inds]
    logs=np.array([x[1] for x in data])
    assert abs(lm(logs)-float(a['ln_sat']))<1.e-7
    Y=[];wt=[];ind=[]
    for j,d in enumerate(data):
        m,w=load(d)
        Y.append(m[:,[observables.index(s) for s in ('Pb','frac','ms','mb','Kb','eb','alphaB')]])
        wt.append(w*np.exp(logs[j]-logsumexp(logs)))
        ind.append(np.full(len(m),j))
    Y=np.vstack(Y);wt=np.concatenate(wt);ind=np.concatenate(ind)
    P,q,M,B,K,e,alpha=Y.T
    assert P.min()>=10. and P.max()<=800. and q.min()>=.001 and q.max()<=1./11.
    np.testing.assert_allclose(q*B,M,rtol=1.e-7)
    assert abs(wt.sum()-1.)<1.e-9
    out=[];per=[]
    for name,l,h,r,s,prior in coverage(tag):
        t=(P>=l)&(P<h)&(q>=r)&(q<s)
        v=wt[t]
        key=dict(shape=tag,band=name,lo=l,hi=h,q0=r,q1=s,prior=prior)
        a0=float(a['ln_sat'])-float(a['ln_null'])
        z=dict(**key,ln_full=a0,n=t.sum(),prob=float(v.sum()),flag=1,status='empty')
        out.append(z)
        if not len(v):continue
        x=v/v.sum()
        pi=np.bincount(ind[t],weights=x,minlength=len(inds))
        z.update(ess=1./(x@x),max_weight=x.max(),peak_law=max(sum(pi[k::len(names)]) for k in range(len(names))),
              raw_BF=np.exp(a0)*v.sum()/prior,status='no repeat check')
        # Repetition labels condition only on Monte Carlo runs. Restore
        # exactly the same reference endpoint on the corresponding repeat.
        checks=[]
        for i in range(nr):
            null,=[d for d in rows if d['rep']==str(i)]
            sel=[k for k,v0 in enumerate(inds) if v0[0]==i]
            prob=pi[sel].sum()*v.sum()
            if not prob>0:continue
            u=x[np.isin(ind[t],sel)]
            row=dict(**key,rep=i,raw_BF=np.exp(logsumexp(logs)-np.log(len(sel))-float(null['ln_null']))*prob/prior,
                     ess=u.sum()**2/(u@u),max_w=u.max()/u.sum())
            checks.append(row);per.append(row)
        if len(checks)==nr:
            bf=[d['raw_BF'] for d in checks]
            reliable=min(d['ess'] for d in checks)>50. and max(d['max_w'] for d in checks)<.10 and max(bf)/min(bf)<2.
            z.update(low=min(bf),high=max(bf),flag=int(not reliable),status='reported' if reliable else 'sensitive')
            if reliable:z['BF']=z['raw_BF']
        if name in ['selected','all','period','mass'] and z['ess']>20:
            for f,p in [('P',P),('M',M),('K',K),('q',q),('e',e),('alpha',alpha)]:
                for suffix,med in zip(['05','16','50','84','95'],quantile(p[t],x)):z[f+suffix]=med
    for name in ['grid','mass','period','all']:
        V=[d for d in out if d['band']==name]
        assert abs(sum(d['prior'] for d in V)-1.)<1.e-9
        assert abs(sum(d.get('raw_BF',0.)*d['prior'] for d in V)-float(a['mixed']))<1.e-6
    write('cell_frac_'+tag,out);write('cell_trial_'+tag,per)
    print(tag,len(out),sum(z['flag']==0 for z in out),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:summarize(tag)

