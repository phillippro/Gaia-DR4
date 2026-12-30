"""Summaries for resolved A+B systems. Match runs, test integration paths,
and never substitute the best recovered mode for a marginalized fit.
"""
from robust_summary import *
import numpy as np
ED={'02':'B0','13':'AB_A','01':'A0','23':'AB_B'}
def num(x):return float(x or 'nan')
def lnmean(x):return lse(x)-log(len(x))
def analyze(rows,fits,prefix='paired'):
    vals={(r['case'],r['rep'],r['j']):r for r in fits};out=[]
    for (c,t),rs in group(rows,'case rep').items():
        assert len(rs)==4,(c,t)
        B={s:vals[c,t,s] for s in '0123'}
        d=dict(case=c,rep=t)
        for r in rs:
            x,y=r['small'],r['large'];tag=ED[x+y]
            v=float(B[y]['logz'])-float(B[x]['logz'])
            assert abs(v-float(r['nested']))<1.e-6
            d['ns_'+tag]=v
            for key in ['overlap','half','bridge','diff']:d[key+'_'+tag]=num(r[key])
        d['closure']=d['bridge_B0']+d['bridge_AB_B']-d['bridge_A0']-d['bridge_AB_A']
        out.append(d)
    summary(prefix+'_paths',out)
    cases=[];edges=[];quant=[]
    for (c,),g in group(out,'case').items():
        key=c.split('-')[0];reps=[r['rep'] for r in g]
        first=vals[c,reps[0],'0'];titles='n_A n_B paired images nrv nhip nrvs nground'.split()
        steps=dict(key=key,case=c,reps=len(g),**{z:first[z] for z in titles if z in first})
        steps['closure']=max([abs(b) for b in floats(g,'closure')],default=np.nan)
        zz={}
        for m,label in enumerate(['0','A','B','AB']):
            a=[vals[c,s,str(m)] for s in reps]; zz[str(m)]=lnmean(floats(a,'logz'))
            b=dict(key=key,case=c,model=label,reps=len(a),logZmean=zz[str(m)])
            for k in a[0]:
                if k in ('case','rep','algorithm','j','seed','proposal'):continue
                q=floats(a,k)
                if q:b[k]=median(q)
            for k in 'logz mB95 mA95 PA50 PB50 MA50 MB50'.split():
                w=floats(a,k)
                if w:b[k+'_range']=max(w)-min(w)
            quant.append(b)
        for (x,y),key0 in ED.items():
            br=floats(g,'bridge_'+key0);samp=floats(g,'ns_'+key0)
            overlap=min(floats(g,'overlap_'+key0))
            half=max(floats(g,'half_'+key0),default=np.nan)
            es=[vals[c,r,m] for r in reps for m in (x,y)]
            v=zz[y]-zz[x]
            q=dict(**steps,test=key0,ln_nested=v,ns_median=median(samp),ns_lo=min(samp),ns_hi=max(samp),
                   min_overlap=overlap,worst_half=half,ess=min(floats(es,'ess')),
                   ns_error=max(floats(es,'error')))
            usable=len(br)==len(g) and overlap>.12 and half<.35
            spread=max(br)-min(br) if br else np.nan
            if br:q.update(ln_bridge=median(br),bridge_lo=min(br),bridge_hi=max(br),spread=spread)
            if usable:
                estimate=median(br);how='bridge';flag=spread>.32
            else:
                estimate=v;how='nested';flag=max(samp)-min(samp)>1.3
            q.update(method=how,ln_selected=estimate,BF=exp(estimate) if abs(estimate)<690 else '',
                     caution=int(len(g)<2 or flag or q['ess']<400),
                     ns_warning=int(len(g)<2 or max(samp)-min(samp)>1.3 or abs(estimate-v)>1.))
            edges.append(q)
            steps['ln_'+key0]=estimate;steps['BF_'+key0]=q['BF'];steps['flag_'+key0]=q['caution']
        # Both measures of B evidence can remain well determined for
        # very uncertain A odds. The exact mixture lies between them.
        a=steps['ln_A0'];b=steps['ln_B0'];h=steps['ln_AB_A']
        t=lse([b,a+h])-np.logaddexp(0,a)
        steps.update(ln_mix=t,BF_mix=exp(t),BF_min=exp(min(b,h)),BF_max=exp(max(b,h)),
            caution_B=steps['flag_B0']|steps['flag_AB_A']|int(abs(h-b)>.30 and steps['flag_A0']),
            closure_selected=b+steps['ln_AB_B']-a-h)
        cases.append(steps)
    # Avoid recording different metadata across the four rows of a case.
    for d in edges:
        for k in list(d):
            if k.startswith(('BF_','flag_')) or (k.startswith('ln_') and k[3:] in ED.values()):del d[k]
    summary(prefix+'_edges',edges);summary(prefix+'_odds',cases);summary(prefix+'_params',quant)
    return cases
def census():
    T=read('paired/targets.csv');C={r['source_id']:r for r in read('paired/data/spurious.csv')}
    out=[]
    for t in T:
        for k,b in enumerate('AB'):
            sid=t[b.lower()+'_id'];r=C[sid]
            f=num(r['astro_circ_freq']);df=num(r['astro_circ_scanangle_freq_offset'])
            out.append(dict(key=t['key'],body=b,id=sid,Pday=(1/f if f else np.nan),
                Pday_angle=(1/(f+df) if f+df else np.nan),PGday=1/num(r['phot_g_freq']) if num(r['phot_g_freq']) else np.nan,
                log10_fap=r['astro_circ_freq_fap'],log10_fap_angle=r['astro_circ_scanangle_freq_fap'],
                angle_significance=r['astro_scanangle_sig35'],angle_phot=r['phot_g_scanangle_sig24'],corr_ipd=r['phot_g_corr_ipd']))
    summary('paired_scanning',out)
if __name__=='__main__':
    analyze(stack('paired/results/bridge_*.csv'),stack('paired/results/fit_*.csv'));census()

