"""Apply two precomputed sky projections to interacting controls and examples.
The threshold depends only on measurement errors and no-satellite controls.
Use the norm as a diagnostic of excess motion, with no period selection.
"""
import sys,math,collections
from host_summary import H,D,R,read,table
import numpy as np
from scipy.stats import ncx2
def build(write=False):
    source={int(r['job']):r for r in read(R/'example_spectra.csv')if r['retained']=='1'}
    ids=list(source);assert len(ids)==48
    controls=[i for i,j in enumerate(ids)if source[j]['model']in ('A','0')]
    assert len(controls)==9
    good={int(r['job']) for r in read(R/'example_span.csv')if r['job']!='0'and r['clear_001']=='1'}
    dates=collections.defaultdict(list)
    for f in ('sum_dates','sum_extended'):
        for v in read(D/'inputs'/(f+'.csv')):
            if v['hd']=='206893':dates[v['program']].append(v)
    forecast={(int(r['job']),r['date']):r for r in read(H/'held_predictions.csv')+read(H/'prior_dates.csv')}
    assert len(forecast)==10176+576
    sigma=math.sqrt(2.)*30.
    all_rows=[];sums=[];sensitivity=[]
    for mode,tag in [('B',''),('B-c','contrast_')]:
        groups=collections.defaultdict(list)
        for v in read(D/'tables'/'sum'/(tag+'alias_206893_transform.csv')):
            assert v['season']=='0'
            groups[v['plan'],v['rep']].append(v)
        assert len(groups)==15
        for (plan,rep),rows in groups.items():
            g=dates[plan]
            Q=np.array([[float(r['c%02d'%i]) for i in range(32)]for r in rows])
            v=np.array([float(r['mean']) for r in rows])
            np.testing.assert_allclose(Q@Q.T,np.eye(len(Q)),atol=1.e-9)
            t=np.array([float(u['bmjd'])for u in g]);x=(t-t.mean())/365.25
            K=np.kron(np.stack([x**p for p in range(3)],axis=1),np.eye(2))
            assert np.max(abs(Q@K))<1.e-8
            sky=np.empty((len(ids),32))
            for i,k in enumerate(ids):
                for a,u in enumerate(g):
                    r=forecast[k,u['utc']]
                    for b,axis in enumerate('en'):
                        rel,star,B,c=[float(r[q+'_'+axis])for q in ('rel','a','b','c')]
                        assert abs(rel+star-B)<1.e-8
                        sky[i,a*2+b]=1000.*(rel-c if tag else B)
            proj=sky@Q.T-v
            magnitude=np.linalg.norm(proj,axis=1)
            cap=max(5.,magnitude[controls].max())
            baseline=ncx2.isf(.01,len(Q),(5./sigma)**2)
            cut=ncx2.isf(.01,len(Q),(cap/sigma)**2)
            direct=ncx2.sf(baseline,len(Q),(magnitude/sigma)**2)
            adj=ncx2.sf(cut,len(Q),(magnitude/sigma)**2)
            assert np.isfinite(adj).all() and max(adj[controls])<=.0100001
            # The least responsive example also sets the minimum power
            # at every precision within a fixed orthonormal projection.
            from scipy.optimize import brentq
            valid=[i for i,j in enumerate(ids)if j in good]
            i=min(valid,key=magnitude.__getitem__)
            def tail(sd):
                scale=2.*sd**2
                limit=ncx2.isf(.01,len(Q),cap**2/scale)
                return ncx2.sf(limit,len(Q),magnitude[i]**2/scale)
            target=brentq(lambda sd:tail(sd)-.90,1.,2000.)
            assert abs(tail(target)-.90)<1.e-8
            sensitivity.append(dict(mode=mode,plan=plan,rep=rep,df=len(Q),weakest=ids[i],
                        n=len(valid),envelope=cap,norm=magnitude[i],sd90=target,
                        **{'p_'+str(s):tail(s)for s in (10,20,30,50,75,100,150)}))
            for i,j in enumerate(ids):
                r=source[j]
                all_rows.append(dict(mode=mode,plan=plan,rep=rep,df=len(Q),job=j,
                                     model=r['model'],delta=r['delta_total'],norm=float(magnitude[i]),
                                     envelope=float(cap),sigma=sigma,power5=float(direct[i]),power=float(adj[i])))
            for title,ix in [('controls',controls),('close',[i for i,j in enumerate(ids)if source[j]['model']=='AB' and float(source[j]['delta_total'])<=2.]),
                            ('long',[i for i,j in enumerate(ids)if j in good])]:
                assert ix
                sums.append(dict(mode=mode,plan=plan,rep=rep,df=len(Q),group=title,n=len(ix),
                      envelope=float(cap),min_norm=float(min(magnitude[ix])),median_norm=float(np.median(magnitude[ix])),
                      max_norm=float(max(magnitude[ix])),lo=float(min(adj[ix])),median=float(np.median(adj[ix])),
                      hi=float(max(adj[ix])),raw_max=float(max(direct[ix])),weakest=ids[ix[int(np.argmin(adj[ix]))]]))
    table('contrast_predictions',all_rows,write)
    table('contrast_projection',sums,write)
    table('contrast_sensitivity',sensitivity,write)
    print(len(all_rows),'trajectory projections',len(sums),'summaries')
if __name__=='__main__':build('--write'in sys.argv)
