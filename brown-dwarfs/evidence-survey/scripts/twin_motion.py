"""Summaries of the frequency-restricted Luhman 16 fits and physical SMC.

Keep the per-replication numbers, the volume of the tested prior window,
both integration methods and the influence of individual starting states.
Reported MC scatter is not a posterior credible interval.
"""
from robust_summary import *
from statistics import mean
import numpy as np
from math import log10
def names(j,k):
    return ('0','A','B','AB')[k]+'_'+('0','A','B','AB')[j]
def columns(a):
    z=floats(a,'lnBF')
    return dict(n=len(a),lnBF=lse(z)-log(len(z)),log_spread=max(z)-min(z),
             BF=mean(floats(a,'BF')),BF_median=median(floats(a,'BF')),
             BF_lo=min(floats(a,'BF')),BF_hi=max(floats(a,'BF')),
             weighted=mean(floats(a,'weighted')))
def nested():
    fits={(r['case'],r['j'],r['rep']):r for r in stack('twins/m97/s_*.csv')};z=[]
    for p in stack('twins/m97/e_*.csv'):
        h=p['h'];g=p['part'];k=p['k']
        u=fits[p['case']+'-'+g+h,k,p['r']]
        base=dict(case=p['case'],side=h,parent=p['j'],model=k,test=names(int(p['j']),int(k)),region=g,
                  prior=float(p['prior']),rep=p['r'],source_rep=p['base_rep'],samples=p['n'])
        for t in ['P','m','a','K','e','frac']:
            for q in ['16','50','84']:
                base[t+q]=float(u[t+h+q])
        for v in 'nested bridge overlap half gap nested_weighted bridge_weighted'.split():base[v]=float(p[v])
        base.update(ess=float(u['ess']),live=u['n_live'],err=u['error'])
        z.append(base)
    if not z:return {}
    summary('twin97_runs',z)
    tab={}
    for (c,test,g),a in group(z,'case test region').items():
        r=dict(case=c,test=test,side=a[0]['side'],region=g,prior=a[0]['prior'],n=len(a))
        join(r,a,'ess overlap',[min],[''])
        join(r,a,'half',[max],[''])
        join(r,a,'bridge nested bridge_weighted P50 m50 a50')
        join(r,a,'P16 P84 m16 m84',[median],[''])
        gaps=[abs(v['gap']) for v in a];r.update(max_gap=max(gaps),BF_bar=exp(r['bridge_mid']),BF_nested=exp(r['nested_mid']),
                      weighted_bar=exp(r['bridge_weighted_mid']))
        r['caution']=int(len(a)<2 or r['overlap']<.01 or r['max_gap']>1. or
            r['bridge_hi']-r['bridge_lo']>.65 or r['half']>.45)
        tab[c,test,g]=r
    summary('twin97',list(tab.values()))
    return tab
def smc(tab,refined=False):
    obs=[r for r in stack('twins/smc/log_*.csv') if r['tag']!='test' and
         (r['tag'] in ('lurefine','lublue'))==refined]
    suffix='_large' if refined else ''
    if not obs:return
    for r in obs:
        j=int(r['parent']);k=j+int(r['add']);r['test']=names(j,k)
        assert abs(float(r['weighted'])-float(r['prior'])*float(r['BF']))<1.e-8
    summary('twin_smc_runs'+suffix,obs)
    rows={};cal=[]
    base={(r['case'],names(int(r['j']),int(r['k'])),float(r['qmin'])):r for r in read('results/twin_restricted.csv')}
    broad={r['case']:r for r in read('results/twin_odds.csv')}
    keys='case test region q_min'
    for key,a in group(obs,keys).items():
        c,test,g,q=key;f=float(q)
        assert len({v['seed'] for v in a})==len(a)
        z=dict(zip(keys.split(),key));z.update(prior=a[0]['prior'],**columns(a))
        join(z,a,'ancestor_ess N alive',[min],[''])
        join(z,a,'largest_family prior_check worst_step',[max],[''])
        join(z,a,'P16 P50 P84 m16 m50 m84 m95 f50 f95 K50 alpha50 e50 p97 p974 Gaia50 images50 RV50 mA_sys50 mB_sys50',[median],[''])
        join(z,a,'m95 p97 p974',[min,max],['lo','hi'])
        z['caution']=int(len(a)<3 or z['ancestor_ess']<40 or z['largest_family']>.10 or z['log_spread']>.60 or z['worst_step']>.08)
        other=None
        if g!='all':
            other=tab.get((c,test,g),{}).get('BF_bar')
        elif f>.001:
            other=base.get((c,test,f),{}).get('BF')
        elif c in broad:
            other=broad[c].get('BF_'+test.replace('_0','0'))
        if other:
            z['BF_reference']=float(other);z['ln_method_diff']=z['lnBF']-log(float(other))
            z['method_warning']=int(abs(z['ln_method_diff'])>.65)
        rows[c,test,g,f]=z
    summary('twin_smc'+suffix,list(rows.values()))
    # Independent integration of the two disjoint period regions.
    route=[]
    for (c,t,g,f),z in rows.items():
        if g!='in' or (c,t,'out',f) not in rows:continue
        r=rows[c,t,'out',f]
        assert abs(float(r['prior'])+float(z['prior'])-1.)<1.e-8
        s=z['weighted']+r['weighted']
        a=dict(case=c,test=t,in_prior=z['prior'],in_conditional=z['BF'],out_conditional=r['BF'],in_weighted=z['weighted'],
               out_weighted=r['weighted'],sum=s,p_in=z['weighted']/s,n_in=z['n'],n_out=r['n'],caution=int(z['caution'] or r['caution']))
        if (c,t,'all',f) in rows:
            m=rows[c,t,'all',f];a.update(direct=m['BF'],p_direct=m['p97'],gap=log(s)-m['lnBF'])
        route.append(a)
    summary('twin_volume'+suffix,route)
    # For a posterior truncated at q0, predict the direct evidence with a
    # stricter cut q1. Explicitly show the number of supporting families.
    steps=[]
    for (c,t,g,f),small in rows.items():
        if g!='all':continue
        pos=[v for (b,s,part,v) in rows if b==c and s==t and part==g and v<f]
        if not pos:continue
        old=max(pos)
        a=[z for z in obs if z['case']==c and z['test']==t and z['region']==g and float(z['q_min'])==old]
        k='%03d'%round(1000*f)
        if 'above'+k not in a[0]:continue
        z=dict(case=c,test=t,larger_prior=old,smaller_prior=f,upper=.10,n=len(a),direct=small['BF'])
        p=[float(u['above'+k])*float(u['BF'])*log(.1/old)/log(.1/f) for u in a]
        z.update(occupancy=mean(p),lo=min(p),hi=max(p),families=min(floats(a,'families'+k)))
        if mean(p)>0:z['gap']=log(mean(p)/z['direct'])
        steps.append(z)
    summary('twin_smc_steps'+suffix,steps)
if __name__=='__main__':
    fit=nested()
    smc(fit)
    smc(fit,True)

