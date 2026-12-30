"""Combine the measured position likelihoods and the *blind* c predictions.

A predictive density relative to a uniform sky is a field-consistency
diagnostic, not odds of a real source. Compare whole maps and keep every
calibration separate, even if one happens to match the orbit well.
"""
from robust_summary import *
import numpy as np
def combine(x):return lse(x)-log(len(x))
def base():
    t=stack('tables/fringe_model_jul_main_hill_*.csv')
    m={(int(r['rep']),int(r['j'])):r for r in t}
    assert len(m)==15
    a=[]
    for x,g in group(stack('tables/cprior_*.csv')+stack('tables/cmore_*.csv'),'date model').items():
        assert len(g)==3
        assert all(r['seed']==m[int(r['rep']),int(x[1])]['seed'] for r in g)
        z=dict(mjd=x[0],model=x[1],n=len(g),N=g[0]['n'],same=int(g[0]['n_elem']),
               angle_max=max(floats(g,'angle')),conditioning_max=max(floats(g,'conditioning')))
        for k in ['sky','reg','obs','bc','offset']:
            for u in 'EN':
                for s in ('05','16','50','84','95'):
                    col=k+u+s;z[col]=median(floats(g,col))
        a.append(z)
    summary('c_prior',sorted(a,key=lambda x:(x['mjd'],x['model'])))
    return m
def assess():
    m=base()
    out=[];rpt=[];numer=[]
    group0=stack('gravity/astrometry/heldc_*c_[0-9][0-9].csv')
    for key,g in sorted(group(group0,'night task variant prior sigma').items()):
        assert len(g)==15
        z=dict(zip('night task variant prior sigma'.split(),key))
        for k in ('grid','q','radius','edge1','xpeak','ypeak','p95','max_err'):z[k]=g[0][k]
        d={(int(r['rep']),int(r['model'])):r for r in g}
        assert len(d)==15
        scores={}
        for j in range(5):
            h=[d[i,j] for i in range(3)]
            t=[float(m[i,j]['logz']) for i in range(3)]
            y=floats(h,'ln_relative_uniform')
            s=combine([u+v for u,v in zip(t,y)])-combine(t)
            scores[j]=s,y
            rpt.append(dict(**z,model=j,n_rep=3,ln_relative_uniform=s,lo=min(y),hi=max(y),
             max_split=max(floats(h,'split')),min_eff=min(floats(h,'unique_ess')),
             highest=max(floats(h,'max_weight')),outside=max(floats(h,'outside'))))
        for l,u in [(0,1),(0,2),(1,3),(1,4),(1,2),(4,3)]:
            f=[d[i,j] for i in range(3) for j in (l,u)]
            gain=scores[u][0]-scores[l][0]
            reps=np.array(scores[u][1])-np.array(scores[l][1])
            r=dict(**z,small=l,large=u,ln_priorpred=scores[l][0],ln_pred=scores[u][0],
                   ln_update=gain,lo=reps.min(),hi=reps.max(),median=np.median(reps),
                   min_eff=min(floats(f,'unique_ess')),max_split=max(floats(f,'split')),
                   highest=max(floats(f,'max_weight')),outside=max(floats(f,'outside')))
            out.append(r)
    for key,g in group(out,'night prior sigma small large').items():
        x=[r for r in g if r['variant']=='standard']
        if len(x)<2:continue
        a=dict(zip('night prior sigma small large'.split(),key))
        join(a,x,'ln_update ln_pred ln_priorpred')
        a['min_ess']=min(floats(x,'min_eff'));a['maxweight']=max(floats(x,'highest'))
        a['out']=max(floats(x,'outside'));a['split']=max(floats(x,'max_split'))
        a['grid_change']=max(a['ln_update_hi']-a['ln_update_lo'],a['ln_priorpred_hi']-a['ln_priorpred_lo'])
        a['repeat_change']=max(r['hi']-r['lo'] for r in x)
        a['numerical_flag']=int(a['min_ess']<100 or a['maxweight']>.05 or a['split']>.25 or a['grid_change']>.15 or a['repeat_change']>.7 or a['out']>.01)
        numer.append(a)
    summary('c_densities',rpt);summary('c_update',out);summary('c_grid_check',numer)
if __name__=='__main__':assess()
