"""Cross-predictions from the historical orbits to entire fields of view.
Each map and each prior is a separate sensitivity check. Never multiply the
marginal predictive probabilities from different dates.
"""
from robust_summary import *
import itertools
def logavg(v):return lse(v)-log(len(v))
def forecasts():
    out=[]
    for key,g in sorted(group(stack('tables/b_prior_*.csv'),'hd night j').items()):
        u=dict(zip(('hd','night','model'),key),n=len(g),mjd=g[0]['mjd'])
        for loc,p in itertools.product(('east','north'),('025','16','50','84','975')):
            u[loc+p]=median(floats(g,loc+p))
        u['ess0']=min(floats(g,'ess'))
        out.append(u)
    summary('field_prediction',out)
def scores():
    a=stack('tables/b_score_*.csv')
    d=[];c={}
    # Equal mixture over independent estimates of a posterior expectation.
    for k,g in group(a,'hd night folder task variant prior registration j').items():
        hd,n,f,i,v,r,w,j=k
        assert len(g)==(3 if f=='supplement' else 2)
        x=dict(zip('hd night folder task variant prior registration model'.split(),k),
            reps=len(g),max_err=g[0]['max_err'],p95=g[0]['p95'],edge=g[0]['edge1'],east=g[0]['xpeak'],north=g[0]['ypeak'])
        x.update(field_ln=g[0]['field_ln'],ln=logavg(floats(g,'lnrel')),min_ess=min(floats(g,'ess')),
                 max_weight=max(floats(g,'max_weight')),prior_off=max(floats(g,'outside')),
                 close=median(floats(g,'off1')))
        delta=floats(g,'lnrel')
        x['rng']=max(delta)-min(delta)
        x['coverage']=int(x['min_ess']>=50 and x['max_weight']<.05 and x['rng']<=.70)
        x['grid']=int(float(x['edge'])<.02 and float(x['max_err'])<.05 and float(x['p95'])<.01)
        x['ok']=x['coverage']*x['grid']
        for b in ('50','90','99'):x['ln'+b]=logavg(floats(g,'mix'+b))
        d.append(x);c[(hd,n,f,i,r,w,j)]=x
    summary('field_scores',d)
    h=[]
    for k,y in c.items():
        hd,n,f,i,r,w,j=k
        if int(i)>7:continue
        for large in {'0':'12','1':'34','2':'3'}.get(j,''):
            if (hd,n,f,i,r,w,large) not in c:continue
            z=c[hd,n,f,i,r,w,large]
            u={b:y[b] for b in ['hd','night','folder','task','variant','prior','registration']}
            u.update(smaller=j,larger=large,check=min(y['ok'],z['ok']),miness=min(y['min_ess'],z['min_ess']),
                     pred_smaller=y['ln'],pred_larger=z['ln'])
            for a in ('','50','90','99'):u['change'+a]=z['ln'+a]-y['ln'+a]
            h.append(u)
    summary('field_update',h)
    q=[]
    for k,g in sorted(group(d,'hd night folder variant model prior registration').items()):
        if k[3]!='standard':continue
        assert len(g) in (1,4)
        u=dict(zip('hd night folder variant model prior registration'.split(),k),ntest=len(g))
        for col in ('ln','east','north','field_ln'):
            t=floats(g,col);u['range_'+col]=max(t)-min(t)
        q.append(u)
    summary('field_convergence',q)
if __name__=='__main__':forecasts();scores()
