"""Out-of-sample comparison under matched astrometric nuisance priors.

A held-out interval has likelihood Z(all)/Z(retained). Integrate the
discrete nuisance model before taking this ratio on each side. All options
share the same projected nuisance coordinates with the same flat measure.
The four-block score is a descriptive sum with overlapping training data.
The two halves are separate tests and are never added to the block score.
"""
from robust_summary import *
def run():
    data=read('results/k1_blocks.csv')
    T='full red slow smooth arc curve depth step turn'.split()
    w={(r['tag'],int(r['fold'])):r for r in data}
    suffix=['','_2','_4']
    labels=['0','small','binary']
    assert len(w)==len(data)==len(T)*len(suffix)*7
    raw=group(stack('wide/k1/pred_*.csv'),'tag model fold')
    bands=dict(linear=T[:1],correlated=T[:4],curvature=T[:6],all=T,only_curve=['curve'],
               gap=T[6:],curve_turn=['curve','turn'])
    out=[];blocks=[];parts=[]
    for name,opts in bands.items():
        prior=[-log(len(opts))]*len(opts)
        z={};delta={};runs={}
        for j,s in enumerate(suffix):
            for fold in range(7):
                g=[w[(tag+s,fold)] for tag in opts]
                keep=set(int(r['kept']) for r in g)
                assert len(keep)==1
                q=[p+float(r['logz']) for p,r in zip(prior,g)]
                a=z[j,fold]=lse(q)
                delta[j,fold]=z[j,0]-a
                for tag,p in zip(opts,q):
                    parts.append(dict(option=name,hypothesis=labels[j],fold=fold,model=tag,kept=g[0]['kept'],
                                      prior=1./len(opts),posterior=exp(p-a)))
                assert abs(sum(exp(p-a) for p in q)-1.)<1.e-9
                if j:
                    rows=[raw[tag,s[-1],str(fold)] for tag in opts]
                    assert all(len(b)>=2 and len(set(x['seed'] for x in b))==len(b) for b in rows)
                    # First two repetitions are available for every design.
                    for i in (0,1):
                        runs[j,fold,i]=lse([p+float(sorted(b,key=lambda r:int(r['rep']))[i]['logz']) for p,b in zip(prior,rows)])
                    assert abs(lse([p+lse(floats(b,'logz'))-log(len(b)) for p,b in zip(prior,rows)])-a)<1.e-7
        for j in (1,2):
            bf=z[j,0]-z[0,0]
            scores=[];series=[]
            for k in range(1,7):
                gain=delta[j,k]-delta[0,k]
                check=bf-(z[j,k]-z[0,k])
                assert abs(check-gain)<1.e-8
                trial=[runs[j,0,i]-runs[j,k,i]-delta[0,k] for i in range(2)]
                scores.append(gain);series.append(trial)
                blocks.append(dict(option=name,hypothesis=labels[j],fold=k,held=int(w['full',k]['omitted']),
                       pred0=delta[0,k],pred=delta[j,k],gain=gain,ratio=exp(gain),
                       gain_one=trial[0],gain_two=trial[1]))
            f=[exp(runs[j,0,i]-z[0,0]) for i in (0,1)]
            tr=[sum(p[i] for p in series[:4]) for i in (0,1)]
            row=dict(option=name,models=' '.join(opts),hypothesis=labels[j],baseZ=z[0,0],bodyZ=z[j,0],
                     lnBF=bf,BF=exp(bf),repeat_low=min(f),repeat_high=max(f),
                     cv=sum(scores[:4]),cv_low=min(tr),cv_high=max(tr),positive=sum(v>0 for v in scores[:4]),
                     lowest=min(scores[:4]),highest=max(scores[:4]),early=scores[4],late=scores[5])
            out.append(row)
            print(name,labels[j],*[round(row[k],3) for k in ('BF','cv','cv_low','cv_high','early','late')])
    summary('k1_average',out);summary('k1_average_blocks',blocks);summary('k1_nuisance',parts)
if __name__=='__main__':run()
