"""One visit or group at a time, using the contracted full posterior.
The normal-equation identity can be exact for a parameter draw while
importance sampling on a reduced data set can still have long tails.
"""
from robust_summary import *
from wide_profile_view import unique
def tables():
    tests=[]
    for machine in ('mac','pi'):
        t=read('extended/influence_'+machine+'.csv')
        assert max(floats(t,'worst'))<4.e-6
        tests.append(dict(machine=machine,checks=sum(floats(t,'n')),max_error=max(floats(t,'worst'))))
    summary('influence_checks',tests)
    raw=stack('extended/influence/drop_*.csv')
    full=unique(read('results/extended_edges.csv')+read('results/anchor_edges.csv'),'case test')
    focus=unique([s for s in read('results/wide_profile_refits.csv')+read('results/anchor_profile_refits.csv')
             if s['case'].startswith('hd107692') and s['region']=='fourfive' and float(s['mass'])==60.],'case edge')
    output=[]
    for (case,kind,mask),u in sorted(group(raw,'case kind mask').items()):
        assert len(u)==8,(case,kind,mask,len(u))
        g=unique(u,'rep j')
        for extra,edge in enumerate(['B0','AB_A']):
            v={k:x for k,x in u[0].items() if k not in 'rep j draws delta ess peak chi meanP Pgt180'.split()}
            v['edge']=edge
            posterior=[]
            for i in ['0','1']:
                a,b=(g[i,str(j+extra)] for j in [0,2])
                posterior.append(dict(rep=i,delta=float(b['delta'])-float(a['delta']),
                       ess=min(float(x['ess']) for x in (a,b)),peak=max(float(x['peak'])for x in (a,b)),
                       chi0=a['chi'],chi1=b['chi'],meanP=b['meanP'],Pgt180=b['Pgt180']))
            join(v,posterior,'delta chi0 chi1 ess peak meanP Pgt180')
            orig=full[case,edge] if kind=='full' else focus[case,edge]
            v['original_BF']=orig['BF']
            v['original_flag']=orig['caution']
            v['ln_hint']=log(float(orig['BF']))+v['delta_mid']
            v['BF_hint']=exp(v['ln_hint']) if abs(v['ln_hint'])<600 else ''
            v['scatter']=v['delta_hi']-v['delta_lo']
            v['warning']=int(v['scatter']>.32 or v['ess_lo']<100 or v['peak_hi']>.05 or int(v['original_flag']))
            output.append(v)
    for k,u in group(output,'case kind edge type').items():
        for i,x in enumerate(sorted(u,key=lambda x:-abs(x['delta_mid']))):x['rank']=i+1
    summary('influence_all',output)
    summary('influence_first',[v for v in output if v['rank']<=3])
    for v in output:
        if v['mask']=='b148' and v['edge']=='B0':
            print(v['case'],v['kind'],*(round(float(v[k]),3)for k in 'original_BF delta_mid BF_hint chi0_mid chi1_mid ess_lo peak_hi rank warning'.split()))
if __name__=='__main__':tables()
