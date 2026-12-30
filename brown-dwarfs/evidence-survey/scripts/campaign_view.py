"""Report independent mock campaigns. Keep separate thresholds, physical
alternatives, adverse correlations with the spectrum and underperforming visits.
Nothing here is an observed Bayes factor or detection probability for this target.
"""
from robust_summary import *
import statistics as st
keys='program data n model fit contam v sky dim'
base='spectral/profiles/design_campaign_'
def retrieve(s):return {int(r['i']):r for r in read('results/cd_design_dates.csv')}
def decode(rows,code):
    return ' '.join(rows[int(k)]['date'] for k in code.split())
def dates():
    rows=retrieve(None)
    valid=read(base+'validate.csv')
    assert len(valid)==5*285 and max(floats(valid,'max_error'))<1.e-6
    chosen=[]
    for (program,n),u in group(read(base+'dates.csv'),'program n').items():
        r,=[x for x in u if int(x['target_rank'])==1]
        row=dict(program=program,n=n,v=r['v'],v_dates=decode(rows,r['v']),sky=r['sky'],sky_dates=decode(rows,r['sky']),
            candidates=len(u))
        for key in ('target','late','drift','shift'):
            row[key]=r[key]
            z=max(u,key=lambda t:float(t[key]))
            row[key+'_best']=z[key];row[key+'_dates']=decode(rows,z['sky'])
        chosen.append(row)
    assert len(chosen)==15
    return chosen
def average(d,k):return sum(floats(d,k))/len(d)
def summarize(data,valid=False):
    info=retrieve(None)
    u=[];rates=[]
    for key,g in group(data,keys+' score nominal').items():
        r={k:g[0][k] for k in (keys+' score nominal').split()}
        r['v_dates']=decode(info,r['v']);r['sky_dates']=decode(info,r['sky'])
        z=set(int(q['test']) for q in g)
        assert z==({1,2} if valid else {3,4})
        assert len(g)==5*2*3*(1+int(r['contam']))
        n=int(g[0]['ntrial'])
        assert all(int(q['ntrial'])==n for q in g)
        assert all(abs((float(t['rate_A'])*int(t['nA'])+float(t['rate_noA'])*(n-int(t['nA'])))/n-float(t['pass_rate']))<1.e-7 for t in g)
        r.update(simulations=n,standard_error_bound=.5/sqrt(n))
        for (v,),s in group(g,'test').items():
            a=s[0]
            assert all(t['threshold']==a['threshold'] and t['cal']==a['cal'] for t in s)
            r['bound'+v]=a['threshold'];r['limits'+v]=' '.join(a[k] for k in ['limiting','scenario','night','ast'])
        null=[t for t in g if t['truth'] in ('response','steady')]
        pair=max([(float(t[k]),t['truth'],t['world'],t['bad'],k,t['test'],int(t['nA']) if k=='rate_A' else n-int(t['nA']))
            for t in null for k in ['rate_A','rate_noA']])
        r['worst_fp']=pair[0];r['which_fp']=' '.join(pair[1:6]);r['worst_n']=pair[6]
        r['fp_bound_se']=sqrt(pair[0]*(1.-pair[0])/pair[6])
        for (truth,world,bad),s in group(g,'truth world bad').items():
            assert len(s)==2
            q=dict(**{k:r[k] for k in (keys+' score nominal').split()},truth=truth,world=world,bad=bad,
                 mean=average(s,'pass_rate'),minimum=min(floats(s,'pass_rate')),maximum=max(floats(s,'pass_rate')),
                 noA=average(s,'rate_noA'),withA=average(s,'rate_A'))
            rates.append(q)
            if world=='empirical' and bad=='0':
                r[truth]=q['mean'];r[truth+'_min']=q['minimum'];r[truth+'_max']=q['maximum']
                r[truth+'_noA']=q['noA'];r[truth+'_withA']=q['withA']
            elif truth in ['target','shift']:
                r[truth+'_'+world+('_bad' if bad=='1' else '')]=q['mean']
        for t in ['target','shift','coupled']:
            subset=[x for x in g if x['truth']==t]
            r[t+'_worst']=min(a for k in ['rate_A','rate_noA'] for a in floats(subset,k))
        u.append(r)
    return u,rates
def main():
    d=dates()
    summary('cd_campaign_dates',d)
    check=summarize(read(base+'test.csv'),valid=True)
    assert len(check[0])==16
    items=list(D.glob(base+'data_*.csv'))
    if not items:return
    assert len(items)==21
    data=stack(base+'data_*.csv')
    results,rates=summarize(data)
    assert len(results)==285*4
    assert set(group(data,keys))==set(group(read(base+'validate.csv'),keys))
    summary('cd_campaign',results)
    summary('cd_campaign_scenarios',rates)
    key=[r for r in results if r['score']=='large' and r['nominal']=='0.01']
    summary('cd_campaign_short',[r for r in key if r['data']=='veo' and r['fit']=='offset' and
        r['model'] in ('none','30','100','late','early','excess')])
if __name__=='__main__':main()
