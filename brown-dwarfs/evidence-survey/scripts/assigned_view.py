"""Exact additive decomposition in log evidence for shared A and B reflexes.

Four combinations of absolute sky and velocity location. The split first
averages the two switch orders. Remove A's direct velocity signal before
turning on B's, both at fixed sky location. A0 and B0 are counterfactuals.
For the physical alternatives report the ratio to the unperturbed system
and the relative ratio separately.
"""
from robust_summary import *
import statistics
root='spectral/profiles/'
keys=['joint_target','fixed_target','joint_allfraction','fixed_allfraction']
letters=['00','AA','BB','AB','BA','A0','B0']
def lm(g,k='logZ'):
    u=floats(g,k)
    return lse(u)-log(len(u))
def scores(g):
    Z={k:lm(a) for (k,),a in group(g,'assignment').items()}
    assert set(Z)==set(letters)
    d=lambda h,t:Z[h]-Z[t]
    sky=.5*(d('BB','AB')+d('BA','AA'))
    vb=.5*(d('BB','B0')+d('AB','A0'))
    va=.5*(d('B0','BA')+d('A0','AA'))
    total=d('BB','AA')
    assert abs(total-sky-va-vb)<1.e-8
    return dict(AA_vs_null=exp(d('AA','00')),BB_vs_null=exp(d('BB','00')),BB_vs_AA=exp(total),
        log_ratio=total,sky=sky,turn_on_B_RV=vb,turn_off_A_RV=va,
        sky_if_RV_B=d('BB','AB'),sky_if_RV_A=d('BA','AA'),sky_if_neither=d('B0','A0'),
        sky_B_vs_null=d('B0','00'),sky_A_vs_null=d('A0','00'),
        ess_min=min(floats(g,'ess')),peak_max=max(floats(g,'maxw')),
        worst_check=max(floats(g,'check')),**{'ln_'+k:v for k,v in Z.items()})
def run(path='assign',pilot=False):
    terms=stack(root+path+'/*_terms.csv');edges=stack(root+path+'/*_edges.csv')
    pooled=stack(root+path+'/*_pool.csv')
    full=[];blocks=[];diag=[]
    for (case,cap),data in group(terms,'case cap').items():
        n=3 if case.endswith('target') else 2
        assert len(data)==7*7*n
        for law in sorted(set(q['law'] for q in data))+['mix']:
            a=[q for q in data if q['law']==law or law=='mix']
            g=[]
            for r in range(n):
                s=[q for q in a if int(q['rep'])==r]
                b=dict(case=case,cap=cap,law=law,rep=r,**scores(s))
                blocks.append(b);g.append(b)
            b=dict(case=case,cap=cap,law=law,rep='mix',**scores(a))
            for k in ['AA_vs_null','BB_vs_null','log_ratio','sky','sky_if_neither','turn_on_B_RV','turn_off_A_RV']:
                x=floats(g,k);b[k+'_low']=min(x);b[k+'_high']=max(x)
            b['log_spread']=b['log_ratio_high']-b['log_ratio_low']
            b['wide_repeat']=int(b['log_spread']>log(2.) or
                max(b[k+'_high']/b[k+'_low'] for k in ['AA_vs_null','BB_vs_null'])>2.)
            blocks.append(b)
            if law=='mix':
                for k in 'AA BB'.split():
                    p,=[t for t in pooled if (t['case'],t['cap'],t['assignment'])==(case,cap,k)]
                    assert abs(float(p['logZ'])-b['ln_'+k])<1.e-6
                    for q in ['Pb50','ms50','massA50','alphaB50','Kb50','slopeOdd50','m13','near']:
                        b[k+'_'+q]=p[q]
                full.append(b)
    for (case,start,end),g in group(edges,'case left right').items():
        u=[r for r in g if r['flag']=='0']
        row=dict(case=case,start=start,end=end,n=len(g),passed=len(u),min_overlap=min(floats(g,'overlap')),
                 median_overlap=median(floats(g,'overlap')),flag=int(len(u)<len(g)))
        if u:
            row.update(max_diff=max(abs(z) for z in floats(u,'comparison')),ess=min(floats(u,'ess')))
        if len(g)==len(u):
            vals=[];ref=[]
            for (law,r),z in group(g,'law rep').items():
                a,=[p for p in terms if (p['case'],p['law'],p['rep'],p['assignment'],p['cap'])==(case,law,r,start,'0')]
                v=float(a['logZ'])
                vals.append(v+statistics.mean(floats(z,'bar')));ref.append(v)
            row['bar_ratio']=exp(lse(vals)-lse(ref))
        diag.append(row)
    summary('cd_assignment',full);summary('cd_assignment_laws',blocks)
    summary('cd_assignment_overlap',diag);summary('cd_assignment_samples',pooled)
def smc():
    w=stack(root+'tempered/*_odds.csv');u=[]
    for (case,k,code,law),rows in group(w,'case assignment code law').items():
        fm=[q for q in rows if q['reverse']=='0'];rm=[q for q in rows if q['reverse']=='1']
        assert set(r['rep'] for r in fm)==set(r['rep'] for r in rm) and len(fm)==len(rm)
        a=dict(case=case,assignment=k,code=code,law=law,n=len(fm),N=fm[0]['N'],turns=fm[0]['turns'],
               fwd=median(floats(fm,'lnBF')),reverse=median(floats(rm,'lnBF')),nested=median(floats(fm,'nested')),
               min_family_ess=min(floats(rows,'ess_ancestor')),max_family=max(floats(rows,'top')),
               min_support=min(min(floats(rows,'support0')),min(floats(rows,'support1'))))
        a['spread']=max(floats(rows,'lnBF'))-min(floats(rows,'lnBF'))
        a['bias']=.5*(a['fwd']+a['reverse'])-a['nested']
        a['flag']=int(len(fm)<2 or abs(a['bias'])>1. or a['spread']>1. or a['max_family']>.25)
        u.append(a)
    summary('cd_assignment_tempering',u)
if __name__=='__main__':
    run()
    smc()
