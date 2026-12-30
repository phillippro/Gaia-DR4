"""Check the two-stage importance sampling against all analytic candidates.

Unselected candidates need not be integrated. The control correction
uses the exact analytic mean of each candidate pool. Its expectation is
zero conditional on that pool. Never condition on a surviving selection.
"""
from arc_summary import *
from collections import defaultdict
def analyze(tag,key):
    evidence=read('arcstats/evidence_'+tag)
    survival=read('arcstats/survival_'+tag)
    cells=[];blocks=[]
    for j in (1,2):
        refs=[r for r in evidence if int(r['j'])==j and r['rep']=='mix']
        assert len(refs)==2
        both={r['law']:r for r in refs}
        direct=both['dynamical']
        assert direct['cell']==key and direct['estimation']==tag
        f=float(direct['support'])
        prior,=[r for r in survival if int(r['j'])==j and r['rep']=='mix']
        assert f==float(prior['frac']) and 0.<f<=1.
        arr=load_reps('arc',key,j,[tag])
        pair=defaultdict(dict)
        for r in arr:
            k=(int(r['rep']),int(r['block']),int(r['i']))
            assert r['law'] not in pair[k]
            pair[k][r['law']]=r
        tab=[]
        for k,u in sorted(pair.items()):
            a=u['ellipse'];b=u['dynamical']
            for col in 'seed index trial P phase chosen prob correction poolESS ellipse_pool pool_norm proposal_log choice_log'.split():
                assert a[col]==b[col]
            cprob=float(a['prob']);N=int(a['group'])
            adj=float(a['correction'])
            assert .12/N<=cprob<=1. and int(a['chosen']) in range(N)
            assert abs(float(a['choice_log'])+np.log(cprob*N))<1.e-10
            assert abs(adj-float(a['choice_log'])-float(a['proposal_log']))<1.e-10
            def weight(r):
                if 'logw' in r and r['logw']:
                    assert abs(float(r['bare'])+adj-float(r['logw']))<1.e-7
                return np.exp(float(r['logw'])) if r['keep']=='1' else 0.
            e,z=weight(a),weight(b)
            tab.append(dict(rep=k[0],block=k[1],i=k[2],index=(k[0],int(a['index'])),N=N,
                 p=cprob,w=z,selected=e,mean=float(a['ellipse_pool']),correction=np.exp(adj),
                 norm=float(a['pool_norm']),pooless=float(a['poolESS']),trial=float(a['trial']),period=float(a['P'])))
        def stats(a):
            def col(k):return np.array([r[k] for r in a])
            x=col('selected');m=col('mean');v=col('w')
            den=v.sum()
            if den<=0:return {}
            b=defaultdict(float)
            for t,y in zip(a,v):b[t['index']]+=y/den
            out=dict(tag=tag,cell=key,j=j,side=['Ba','Bb'][j-1],years=direct['years'],method=arr[0]['proposal'],
                n=len(v),evaluated=sum(col('N')),p_min=min(col('p')),p50=np.median(col('p')),
                mean_pool_eff=np.mean(col('pooless')),selection_norm=col('correction').mean(),
                pool_norm=col('norm').mean(),support=f,prior_n=prior['n'],parent_ess=1./sum(y*y for y in b.values()),
                parent_peak=max(b.values()),max_w=v.max()/den,analytic_selected=x.mean(),analytic_all=m.mean(),
                analytic_diff=x.mean()-m.mean(),weighted=v.mean(),bf=v.mean()/f,control=(v-x+m).mean()/f,
                corr=np.corrcoef(v,x)[0,1],shift=(m.mean()-x.mean())/f,top8=np.sort(v)[-8:].sum()/den,
                leave_largest=(den-v.max())/(len(v)-1)/f,relative_sd=np.std(v)/np.mean(v)/np.sqrt(len(v)))
            return out
        row=stats(tab);byrep=[]
        for col in ('bf','peak_binary','n_eff_binary'):
            np.testing.assert_allclose(row[{'bf':'bf','peak_binary':'parent_peak','n_eff_binary':'parent_ess'}[col]],float(direct[col]),rtol=1.e-9)
        np.testing.assert_allclose(row['analytic_selected'],float(both['ellipse']['bf']),rtol=1.e-9)
        for k in sorted({r['rep'] for r in tab}):
            z=stats([r for r in tab if r['rep']==k]);z['rep']=k;blocks.append(z);byrep.append(z)
        for name in ['bf','analytic_all','control','pool_norm','selection_norm']:
            x=np.array([r[name] for r in byrep])
            row.update({name+'_min':x.min(),name+'_max':x.max(),name+'_sem':x.std(ddof=1)/np.sqrt(len(x))})
        cells.append(row)
        print(key,j,row['n'],row['bf'],row['control'],row['analytic_all'],row['parent_ess'],flush=True)
    save('arcstats/pool_'+tag,cells);save('arcstats/selection_'+tag,blocks)
if __name__=='__main__':analyze(*sys.argv[2:])

