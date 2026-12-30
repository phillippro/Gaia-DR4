"""Summarize injection power and null ranks on the compute nodes."""
from recover_light import *
from scipy.stats import norm
def aggregate(tag,k,op,nrep):
    zs=[];inputs=[]
    for r in range(nrep):
        stem=file(k,r,op,tag)
        q=read(BD/(stem+'.csv'))[0]
        with np.load(SAVE/(stem+'.npz'))as f:
            z={t:f[t]for t in f.files}
        assert len(z['null'])==int(q['nnull'])
        assert len(z['P'])==114*int(q['each'])
        assert abs((sum(z['null'].max(axis=1)>=float(q['peak']))+1.)/(len(z['null'])+1.)-float(q['tail']))<1.e-12
        inputs.append(q)
        zs.append(z)
    assert len(set(t['seed']for t in inputs))==nrep
    a={t:np.concatenate([z[t]for z in zs])for t in zs[0]}
    base=dict(key=k,tag=tag,op=op,reps=nrep,nnoise=len(a['null']))
    N=len(a['P']);per=N//nrep
    cuts=[]
    ranks=[]
    for j,q in enumerate(inputs):
        # Hold out this anchor's own noise simulations for the power
        # calculation. Its observed rank uses only its own matched null.
        e=len(zs[j]['null'])
        z=np.delete(a['null'],np.arange(e*j,e*(j+1)),axis=0)
        t=np.quantile(z.max(axis=1),[.90,.95,.99],method='higher')
        cuts.append(t)
        c=zs[j]['null']
        q.update(held10=t[0],held05=t[1],held01=t[2],match01=(c.max(axis=1)>t[2]).mean(),
            match05=(c.max(axis=1)>t[1]).mean(),nullA=(c[:,0]>c[:,1]).mean())
        ranks.append(q)
    limit=np.repeat(cuts,per,axis=0)
    assert len(limit)==len(a['P'])
    host=a['val']>a['alt']
    null1=a['val']>limit[:,2];noise=a['alt']>limit[:,2]
    clock=a['clock'];hit=host&null1
    target=hit&clock
    fixed=a['ideal']>norm.isf(.01)
    stats=dict(detect_any=null1|noise,correct=hit,recovered=target,wrong=noise&~host,alias=hit&~clock,
        at5=host&(a['val']>limit[:,1])&clock,at10=host&(a['val']>limit[:,0])&clock,
        stronger=host,peak_clock=clock,oracle=fixed,any_clock=clock&null1,ln100=target&((a['val']-a['alt'])>2.*np.log(100.)))
    rows=[];j0=np.arange(N)%per
    for i,spec in enumerate(specs(tag)):
        lo,hi,kind,mass,slot=spec
        ix=(j0//int(inputs[0]['each'])==i)
        for key,x in zip(['lo','hi','kind','test','host'],spec):assert np.all(a[key][ix]==x)
        if kind=='mass':assert max(abs(a['mp'][ix]-mass))<1.e-6
        for guard in ([0,5,8] if kind=='mirror'or kind=='mass' and slot else [0]):
            g=ix&(a['guard']>=guard)
            n=g.sum()
            q=dict(**base,host='AB'[slot],lo=lo,hi=hi,kind=kind,test=mass,guard=guard,trials=ix.sum(),kept=n,
                   rate=n/ix.sum(),support=sum(g.reshape(nrep,per).any(axis=1)))
            if n:
                for name,z in stats.items():q[name]=z[g].mean()
                q['hits']=sum(target[g]);q['nright']=sum(hit[g]);q['nwrong']=sum((noise&~host)[g])
                for lab,x in [('alpha',a['alpha']),('mass',a['mp']),('snr',a['power'])]:
                    q[lab+'05'],q[lab+'50'],q[lab+'95']=np.quantile(x[g],[.05,.50,.95])
                # Wilson interval on the raw counts, descriptive only.
                z=norm.isf(.025);p=q['recovered']
                c=p+z*z/(2*n);dr=z*np.sqrt(p*(1.-p)/n+z*z/(4*n*n))
                q['lo_count']=(c-dr)/(1.+z*z/n);q['hi_count']=(c+dr)/(1.+z*z/n)
                for key,z in [('true',target),('ideal',fixed)]:
                    g1=g.reshape(nrep,per).sum(1)
                    rate=(g&z).reshape(nrep,per).sum(1)[g1>0]/g1[g1>0]
                    q[key+'_low']=min(rate);q[key+'_high']=max(rate)
            rows.append(q)
    print(base,min(float(u['tail'])for u in inputs),len(rows),flush=True)
    write(BD/f'rank_{tag}_{k}_{op}.csv',ranks)
    write(BD/f'scores_{tag}_{k}_{op}.csv',rows)
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    x=[('sky',k,'base',12)for k in KEYS]+[('alt',k,op,6)for k in ['w12','w21']for op in ['fixed','floor']]+[('early','w21','nohip',6)]
    aggregate(*x[idx])
if __name__=='__main__':main()
