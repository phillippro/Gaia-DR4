"""Summarize predictive ratios for the 2022 KPIC differential spectrum.
Each sensitivity setting integrates a *single* independent datum. Average
over noise laws and prior draws of A absent or present in the joint fit.
"""
from robust_summary import *
K='spectral/kpic/'
def integral(a,col):return lse(floats(a,col))-log(len(a))
def odds(a,col):
    h=[integral([r for r in a if int(r['j'])==j],col) for j in range(4)]
    keys=dict(A0=h[1]-h[0],B0=h[2]-h[0],ABA=h[3]-h[1],BA=h[2]-h[1],mix=lse(h[2:])-lse(h[:2]))
    return {k:exp(z) for k,z in keys.items()}
def calculate(a):
    rows=[];rep=[];channels=[]
    for (v,setting),t in sorted(group(a,'data offset').items()):
        q=group(t,'rep')
        if any(len(y)<4 for y in q.values()):continue
        b=odds(t,'old');e=odds(t,'updated')
        x=dict(data=v,offset=setting,n=len(q),mu=t[0]['mu'],sigma=t[0]['sigma'])
        for field in b:
            x['old_'+field]=b[field];x['new_'+field]=e[field]
        x['factor']=e['mix']/b['mix']
        for (j,),p in q.items():
            u=odds(p,'old');w=odds(p,'updated')
            rep.append(dict(data=v,offset=setting,rep=j,before=u['mix'],after=w['mix'],factor=w['mix']/u['mix']))
        here=rep[-len(q):]
        join(x,here,'before after factor',(min,max),('min','max'))
        x['minESS']=min(floats(t,'ess'));x['peak_weight']=max(floats(t,'max_weight'))
        for bflag in (0,1):
            ss=[r for r in t if int(r['j'])//2==bflag]
            z0=integral(ss,'old');z1=integral(ss,'updated')
            w0=[exp(float(r['old'])-z0)/len(ss) for r in ss]
            w1=[exp(float(r['updated'])-z1)/len(ss) for r in ss]
            suff=str(bflag)
            def avg(k,w):
                return sum(z*float(r[k]) for r,z in zip(ss,w))
            x['cdf_'+suff]=avg('cdf',w0)
            x['increment_'+suff]=z1-z0
            x['ess_'+suff]=1./sum(z**2/float(r['ess']) for r,z in zip(ss,w1))
            if bflag:
                x['old_peak']=avg('prior_P170',w0);x['new_peak']=avg('post_P170',w1)
                x['old_alias']=avg('prior_alias',w0);x['new_alias']=avg('post_alias',w1)
        assert abs(log(x['factor'])-x['increment_1']+x['increment_0'])<1.e-6
        for (j,),g in group(t,'j').items():
            d=dict(data=v,offset=setting,j=j,n=len(g))
            join(d,g,'pre_pred16 pre_pred50 pre_pred84 pre_wide16 pre_wide50 pre_wide84 post_wide16 post_wide50 post_wide84 post_z50 post_vz50 post_a50 pre_dA50 pre_dB50 post_dA50 post_dB50', (median,),('',))
            join(d,g,'cdf increment');channels.append(d)
        rows.append(x)
    summary('cd_kpic',rows);summary('cd_kpic_models',channels);summary('cd_kpic_repeats',rep)
    return rows
def validate(rows):
    tests=stack(K+'check_*.csv')
    assert max(floats(tests,'error'))<1.e-5
    inputs=read(R/'cd24_odds.csv')
    p=read(R/'cd_doppler.csv')
    for r in rows:
        key=r['data']
        if key.startswith('raw') and r['n']==4:
            z,=[x for x in inputs if x['data']==key.replace('seg','union') and x['law'].count('+')==6]
            assert abs(log(r['old_mix']/float(z['BF_mixed'])))<1.e-6
        if key in ('joint','fixed') and r['n']==3:
            z,=[x for x in p if x['case']==key and int(x['n'])==3]
            assert abs(log(r['old_mix']/float(z['mixed'])))<1.e-6
    print('Verified',len(tests),'law and host contributions. Max sky residual',max(floats(tests,'error')))
if __name__=='__main__':validate(calculate(stack(K+'odds_*.csv')))
