"""Transport finite-time survival comparisons to interacting ε Indi data arcs.

The draws have envelope weights, so the estimator of each normalized
likelihood ratio divides by the old physical fraction and the independent
prior survival fraction. Samples outside the *new* domain get zero weight.
Cluster repeated draws of the same fitted state for the ESS diagnostic.
"""
from robust_summary import *
from statistics import mean
from indi_orbits import piece
def quantile(records,key,p):
    pairs=sorted((float(r[key]),w) for r,w in records)
    target=p*sum(x[1] for x in pairs);c=0.
    for x,w in pairs:
        c+=w
        if c>=target:return x
    raise ValueError()
def main():
    valid=stack('indi/interacting/validate*.csv')
    assert valid and max(floats(valid,'check'))<5.e-5 and max(floats([r for r in valid if r['keep']=='1'],'dt'))<5.e-4
    odds={(r['case'],r['rep']):r for r in read('results/indi_runs.csv') if r['law']=='physical'}
    surv={(r['case'],r['model'],r['years']):r for r in read('results/indi_survival.csv')}
    raw=stack('indi/interacting/move*.csv')
    parts=[];out=[];extreme=[]
    for (label,k,j,year),rows in group(raw,'version case model years').items():
        keep=[];allrep=[];n=0;u=surv[k,j,year]
        # Use the same independent prior denominator for all randomizations.
        prior=float(u['prior'])
        assert prior>0.
        for (rep,),x in group(rows,'rep').items():
            n+=len(x)
            m=int(x[0]['groups'])*int(x[0]['N'])
            assert len(x)==m and len(set((a['block'],a['i']) for a in x))==m
            assert len(set(r['pkin'] for r in x))==1
            p=float(x[0]['pkin']);kin=mean(floats(x,'kept0'))
            assert abs(kin-p)<.085
            f=float(odds[k,rep]['A0' if j=='1' else 'B0'])
            q=group(x,'out')
            good=[r for r in x if r['keep']=='1']
            assert all(r['out']=='pass' and float(r['energy'])<1.e-7 and .001<=float(r['f_new'])<1/11 for r in good)
            assert 0<len(good)<=m
            for r in good:
                assert abs(float(r['logw'])-sum(float(r[v]) for v in ('draw','arc','prior')))<1e-6
            y=[(r,exp(float(r['logw']))*f/(prior*m*p)) for r in good]
            bm=sum(w for _,w in y)
            a=dict(case=k,model=j,version=label,rep=rep,years=year,n=m,prior=prior,K=f,pkin=p,pdraw=kin,
                   passed=len(good),zero_arc=len(q['arc',]),zero_prior=len(q['range',]),keep=len(good)/m,
                   bf=bm,eff=bm**2/sum(w*w for _,w in y),peak=max(w for _,w in y)/bm,
                   newer=sum(int(r['kept0'])==0 for r in good),m95=quantile(y,'m_new',.95))
            parts.append(a);keep.extend(y);allrep.append(a)
        assert len(allrep)>=2
        weights=defaultdict(float)
        total=sum(w for _,w in keep)
        for r,w in keep:weights[r['rep'],r['index']]+=w/total
        bf=total/len(allrep)
        z=dict(case=k,model=j,host=u['host'],version=label,years=year,reps=len(allrep),n=n,
            prior=prior,prior_binom_scale=sqrt(prior*(1-prior)/int(u['prior_n'])),original=u['bf'],
            k_survive=u['bf_retained'],bf_raw=bf,bf_min=min(floats(allrep,'bf')),bf_max=max(floats(allrep,'bf')),
            effective=1./sum(w*w for w in weights.values()),peak=max(weights.values()),pass_n=len(keep),
            flip=sum(w for r,w in keep if r['flip']=='1')/total,nswitched=sum(a['newer'] for a in allrep))
        for key in ('m_new','P','arc','logw','norm'):
            for t in [5,50,95]:z[key+str(t)]=quantile(keep,key,t/100.)
        z['low_support']=int(z['effective']<150 or z['peak']>.05 or z['bf_max']>z['bf_min']*1.5)
        if not z['low_support']:z['bf']=bf
        out.append(z)
        for rank,(r,w) in enumerate(sorted(keep,key=lambda v:-v[1])[:10],1):
            extreme.append(dict(rank=rank,weight=w/total,**r))
    summary('indi_newton',out);summary('indi_newton_runs',parts);summary('indi_newton_weights',extreme)
if __name__=='__main__':main()
