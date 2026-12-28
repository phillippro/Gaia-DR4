"""Paired comparison of primary RV, primary plus CLS, and single-use sky data.

This changes the follow-up data, never the main catalogue inclusion rule.
"""
from search import *
from recoveries import calibrate, rweight, criteria
from collections import Counter

SCENARIOS={'independent':'','correlated':'_corr','intact':'_intact'}
def pairs(st):
    official=by([r for r in st.rows[:1167] if r['dr4']],'dr4')
    labels=read(D/'california.csv')
    more=[]
    for cl in labels:
        if cl['match']!='pass' or cl['dr4'] not in official:continue
        first=official[cl['dr4']]
        i=int(first['star']);j=int(cl['star'])
        if i==j:continue
        other=st.rows[j]
        assert j>=1167 and other['primary']=='CLS' and first['primary'] in ('HARPS','AAT')
        assert other['dr4']==cl['dr4']==first['dr4'] and other['hip']==first['hip'] and other['hip']
        assert st.cal[i]['ast_ok']=='1'
        more.append((i,j))
    assert len(more)==len({i for i,j in more})==len({j for i,j in more})==57
    return sorted(more)

def both(st,i,j):
    a,b=[st.rvdata(k) for k in [i,j]]
    assert not (set(a['ch'])&set(b['ch']))
    full={k:np.r_[a[k],b[k]] for k in a}
    return a,b,full

def run():
    store=Store()
    low=by(read(D/'low_mass_targets.csv'),'dr4')
    plots=groups([s for s in read(D/'anchors.csv') if s['role']=='plot'],'host')
    extra=pairs(store)
    skygrid=grid()
    seed=6281
    labels=[];out=[];start=time.monotonic()
    for index,(i,j) in enumerate(extra):
        a,b,full=both(store,i,j)
        meta=store.rows[i];t=full['day']
        sky=store.gaia(i)
        err0=np.hypot(a['err'],float(store.cal[i]['jitter']))
        err1=np.hypot(b['err'],float(store.cal[j]['jitter']))
        off,_=rvdesign(t,full['ch'],full['activity'])
        d,m=design(i,float(meta['msun']),seed,'primary',None)
        obs=[];ast=[]
        for name in SCENARIOS:
            correlated=name=='correlated'
            # Identical primary realization to search_primary* and independent noise between surveys.
            Y,H=simulate(d,m,a['day'],err0,sky,i,seed,'primary',correlated,a['y'] if name=='intact' else None)
            extraY,_=simulate(d,m,b['day'],err1,None,j,seed,'primary',correlated,b['y'] if name=='intact' else None)
            obs.append(np.vstack([Y,extraY]))
            ast.append(H)
        search=find(t,np.r_[err0,err1],off,np.column_stack(obs),sky,np.column_stack(ast),skygrid)
        v=dict(star=np.full(len(d),i,np.int16),trial=np.arange(len(d),dtype='i2'))
        for key,values in search.items():
            for label,val in zip(SCENARIOS,np.split(values,len(SCENARIOS))):
                v[label+'_'+key]=val.astype('f4')
        out.append(v)
        f=store.rows[j]
        labels.append(dict(star=i,cls_row=j,host=meta['host'],cls_name=f['source_key'],primary=meta['primary'],
            hip=meta['hip'],dr4=meta['dr4'],msun=m,low_pilot=int(meta['dr4'] in low),plot='|'.join(r['planet'] for r in plots[meta['host']]),
            n_primary=meta['nobs'],n_extra=f['nobs'],nights_primary=len(a['day']),nights_extra=len(b['day']),
            years_primary=np.ptp(a['day'])/YEAR,years_extra=np.ptp(b['day'])/YEAR,years_both=np.ptp(t)/YEAR,
            channels=off.shape[1],gaia_transits=sky.n,hip_used=int(sky.h),
            raw_joint_period=v['intact_joint_p'][0],raw_joint_stat=v['intact_joint_stat'][0],
            raw_rv_period=v['intact_rv_p'][0],raw_rv_stat=v['intact_rv_stat'][0]))
        if index%10==0:print(index+1,'of',len(extra),'elapsed',round(time.monotonic()-start,1),flush=True)
    save(R/'second_hosts.csv',labels)
    np.savez_compressed(R/'second_search.npz',**{k:np.concatenate([v[k] for v in out]) for k in out[0]})
    print('Unique hosts',len(labels),Counter(t['primary'] for t in labels),sum(arr(labels,'n_extra')),flush=True)

def summarize():
    base=load(R/'second_search.npz')
    ids=base['star']
    orig=ids.astype(int)*(NPRIMARY+NNULL)+base['trial']
    label=read(R/'second_hosts.csv')
    m=arr(read(D/'rv_stars.csv'),'msun')[ids]
    z=[];cutrows=[];limit={};hosts=[]
    for noise,suffix in SCENARIOS.items():
        src=load(R/('search_primary'+suffix+'.npz'))
        old={k:a[orig] for k,a in src.items()}
        np.testing.assert_array_equal(old['star'],ids)
        np.testing.assert_array_equal(old['trial'],base['trial'])
        new={k:base[noise+'_'+k] if noise+'_'+k in base else val for k,val in old.items()}
        for k in ['gaia_stat','gaia_p']:np.testing.assert_allclose(new[k],old[k],rtol=1.e-5)
        features={}
        for sample,v in [('primary',old),('both',new)]:
            if noise!='intact':
                limit[sample],rates=calibrate(v,sample+'_'+noise)
                cutrows.extend(rates)
                if noise=='correlated' and sample=='both':
                    for r in label:
                        r['raw_joint_flag']=int(number(r['raw_joint_stat'])>limit[sample]['joint'])
            features[sample]=criteria(v,limit[sample])
        prob=rweight(old['e'])
        a,q,p=old['a'],old['q'],old['p']
        logx=np.log10(a/(2.7*m))
        valid=(old['group']==1)&(old['minimum']>=.30)&(old['minimum']<20.)
        for band,b in [('all',True),('jupiter',(q>=.5)&(q<2.)),('heavy',(q>=5.)&(q<20.))]:
            for location,l in [('all',True),('1-2',a<2.),('2-4',(a>=2)&(a<4)),('4-10',a>=4.),
                                   ('inside',abs(logx+.15)<.075),('central',abs(logx)<.075),('outside',abs(logx-.15)<.075)]:
                take=valid&b&l
                un,k=np.unique(ids[take],return_inverse=True)
                w=prob[take].astype(float)
                ws=np.bincount(k,w)
                for metric in ['accurate','within20']:
                    vectors={(s,c):h[c][metric][take] for s,h in features.items() for c in ['rv','joint']}
                    for x,y in [(('primary','rv'),('both','rv')),(('primary','joint'),('both','joint')),
                        (('both','rv'),('both','joint')),(('primary','rv'),('both','joint'))]:
                        first,last=vectors[x],vectors[y]
                        delta=last.astype(int)-first
                        def avg(aa):return np.average(aa,weights=w)
                        diff=avg(delta)
                        d=np.bincount(k,w*delta)
                        se=np.linalg.norm(d-ws*diff)*np.sqrt(len(un)/(len(un)-1))/w.sum()
                        row=dict(noise=noise,band=band,region=location,metric=metric,before='_'.join(x),after='_'.join(y),
                             targets=len(un),trials=len(w),initial=avg(first),final=avg(last),gain=diff,cluster_se=se,
                             gained=avg(delta>0),lost=avg(delta<0),unchanged=avg(delta==0))
                        z.append(row)
                        if location=='all' and band=='all' and metric=='accurate':
                            for number0,n0,n1,wt in zip(un,np.bincount(k,w*first),np.bincount(k,w*last),ws):
                                hosts.append(dict(star=number0,noise=noise,before=row['before'],after=row['after'],
                                         initial=n0/wt,final=n1/wt,gain=(n1-n0)/wt))
                            print(noise,row['before'],row['after'],*(round(row[t],4) for t in ['initial','final','gain','cluster_se']),flush=True)
    save(R/'second_hosts.csv',label)
    save(R/'second_recovery.csv',z);save(R/'second_per_host.csv',hosts);save(R/'second_thresholds.csv',cutrows)

if __name__=='__main__':
    import sys
    if 'summary' not in sys.argv:run()
    summarize()
