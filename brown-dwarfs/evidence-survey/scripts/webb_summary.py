"""Bridge comparisons for two tentative archival Gl 758 positions.
The direct conditional B ratios are most informative here. The forward
and reverse A additions do not close and are flagged independently.
"""
from robust_summary import *
def webb():
    obs=read('inputs/gl758_jwst.csv')
    raw=stack('tables/webb_ratio_??.csv')
    assert len(raw)==36
    stats=[];cycles=[]
    for (k,r),g in group(raw,'case rep').items():
        logb={(int(a['small']),int(a['large'])):float(a['lnBF']) for a in g}
        assert len(logb)==4
        cycles.append(dict(case=k,rep=r,
             gap=logb[0,1]+logb[1,3]-logb[0,2]-logb[2,3],
             A0=exp(logb[0,1]),B0=exp(logb[0,2]),ABA=exp(logb[1,3]),ABB=exp(logb[2,3])))
    for (k,i,j),g in group(raw,'case small large').items():
        assert len(g)==3 and sorted(int(x['rep']) for x in g)==[0,1,2]
        m=dict(case=k,replicates=len(g),**{a['camera']:a[k] for a in obs},
               label=['0','A','B','AB'][int(j)]+'_'+['0','A','B','AB'][int(i)])
        z=floats(g,'lnBF')
        m.update(BF=exp(median(z)),lo=exp(min(z)),hi=exp(max(z)),spread=max(z)-min(z),
           max_loop=max(abs(p['gap']) for p in cycles if p['case']==k))
        join(m,g,'direct')
        join(m,g,'n overlap eff_fwd eff_rev eff_parent ess_posterior',[min],[''])
        join(m,g,'high_parent half high_rev',[max],[''])
        m['local_stable']=int(m['eff_parent']>100 and m['eff_rev']>100 and m['spread']<.1 and m['half']<.05)
        stats.append(m)
    summary('webb_ratios',stats);summary('webb_check',cycles)
if __name__=='__main__':webb()
