"""Independent validation of the J1351 APOGEE prediction and narrow periods.

All columns called se are numerical uncertainty across independent
scrambles (on a log scale). No method is treated as independent of
another extraction of the same data.
"""
from host_guided_view import *
ID='kind vis law matched'
CFG=ID+' nrv tag source'
VARIANTS='plate catalog raw_floor wide mid short_only gaia no_rvs detached'.split()
def probs(x):
    return np.exp(np.array(x)-lse(x))
def leaveout(x):
    v=[x[:i]+x[i+1:]for i in range(len(x))]
    return np.array([lse(z)for z in v])
def scatter(x):
    return stdev(x)*(len(x)-1)/sqrt(len(x))
def analyze(tags,quick=False):
    previous={key(q,ID):q for q in read('results/guide_evidence.csv')
        if q['method']=='joint'and q['tag']in ('priorJoint','pixelJoint','pixelAlt')}
    th=[];plain=[];bands=[];checks=[];changes=[]
    for tag,n in tags:
        a=rows(tag,'main');m=rows(tag,'audit');b=rows(tag,'band')
        if quick:
            from collections import Counter
            completed={k for k,v in Counter(x['rep'] for x in m).items() if v==8}
            a,m,b=([x for x in f if x['rep']in completed]for f in (a,m,b))
            n=len(completed)
            print('Complete replicate sets',sorted(completed))
        assert len(m)==n*8 and n>1 and len(a)==len(m)*len(VARIANTS),(tag,n,len(m),len(a))
        for k in ('verify','proof','velocity','offset','mirror','axis','sky','direct'):bound(m,k,2.e-6)
        bound(m,'quad',.002)
        assert len(set(x['base_seed'] for x in m))==n*8
        assert max(float(x.get('edge',0.))for x in m)<1.e-5
        assert max(abs(float(x['norm'])-1)for x in m)<.015
        checks+=m
        t0={x['base_seed']:x for x in m}
        cats=group(b,'base_seed case')
        for st,g in labels(a,CFG):
            species=members(st)
            comparisons=[('A','null','A0'),('B','null','B0'),('B','A','BA')]
            if len(species)==4:comparisons+=[('both','A','bothA'),('both','null','both0'),('both','B','bothB')]
            G=group(g,'case')
            assert sorted(k[0]for k in G)==sorted(VARIANTS)
            sums={};logs={};parts={};errors={}
            for case in VARIANTS:
                q=sorted(G[case,],key=lambda x:int(x['rep']))
                assert len(q)==n and len(set(x['base_seed']for x in q))==len(q)
                assert [x['base_seed']for x in q]==[x['base_seed']for x in sorted(G['gaia',],key=lambda x:int(x['rep']))]
                num=[];data=[]
                for x in q:
                    t=t0[x['base_seed']]
                    assert key(x,CFG)==key(t,CFG) and x['method']=='replay'and x['source']==x['bank']
                    assert int(x['nrv'])==(70 if x['vis']=='all'else 57)
                    N=int(x['N'])*int(x['repeat']);num.append(N)
                    assert abs(float(t['volume'])*N-float(x['base_mass']))<1.e-6
                    entries=cats.pop((x['base_seed'],case))
                    assert len(entries)==len({key(r,'which region')for r in entries})
                    for r in entries:
                        p=float(r['fraction']);expect=float(r['log_mass'])-float(x[r['which']])
                        assert abs(exp(expect)-p)<1.e-9 and 0<=p<=1.0000000001
                        if r['region']=='all':
                            assert abs(p-1.)<1.e-8 and abs(float(r['prior_band'])-1.)<1.e-8
                    data+=entries
                s=sums[case]=dict(**st,case=case,reps=n,draws=sum(num),accepted=sum(int(x['accepted'])for x in q))
                L=logs[case]={k:[log(float(v['base_mass']))+float(v[k])for v in q]for k in species}
                prior={r['base_seed']:log(float(r['base_mass']))for r in q}
                for k in species:
                    w=qdiag(s,q,k,'base_mass')
                    s[k+'_skyess']=1./sum(w*w/np.array(floats(q,k+'_skyess')))
                    s[k+'_skymax']=max(w*np.array(floats(q,k+'_skymax')))
                    s[k+'_logavg']=lse(L[k])-lse(list(prior.values()))
                    s[k+'_flag']=int(s[k+'_flag'] or s[k+'_skyess']<400 or s[k+'_skymax']>.04)
                for x,y,z in comparisons:
                    contrast(s,q,x,y,z,'base_mass')
                    s['jack_'+z]=scatter(leaveout(L[x])-leaveout(L[y]))
                    s['flag_'+z]=int(s[x+'_flag']or s[y+'_flag']or s['jack_'+z]>.10 or n<4)
                    if case=='gaia'and not quick:
                        before=previous[key(st,ID)]
                        assert abs(s['ln_'+z]-float(before['ln_'+z]))<1.e-7
                plain.append(s)
                for lab,h in labels(data,'region which'):
                    region=lab['region'];k=lab['which']
                    lg=[float(v['log_mass'])+prior[v['base_seed']]for v in h]
                    w=probs(lg)
                    lp=[log(float(v['prior_band']))+prior[v['base_seed']]for v in h]
                    item=dict(**st,case=case,**lab,reps=n,available=len(h),points=sum(int(v['n'])for v in h),
                      prior=exp(lse(lp)-lse(list(prior.values()))),fraction=exp(lse(lg)-lse(L[k])),
                      ess=1./sum(w*w/np.array(floats(h,'ess'))),peak=max(w*np.array(floats(h,'peak'))),
                      largest_run=max(w),ln_over_null=lse(lg)-lse(L['null']))
                    item['flag']=int(item['ess']<100 or item['peak']>.05 or len(h)<n or max(w)>.5)
                    for c in ['pA','planet','alpha','span','wide','pB','moon']+(['near1','near3','near10']if case=='gaia'else []):
                        item[c]=w@floats(h,c)
                    parts[case,region,k]=item
                    bands.append(item)
            for case,s in sums.items():
                if case=='gaia':continue
                for x,y,z in comparisons:
                    e=sums['gaia'];a1=logs[case];a0=logs['gaia']
                    v=leaveout(a1[x])-leaveout(a1[y])-leaveout(a0[x])+leaveout(a0[y])
                    dv=s['ln_'+z]-e['ln_'+z]
                    joint=case not in ('no_rvs','detached','short_only')
                    changes.append(dict(**st,case=case,test=z,conditional=int(joint),previous=e['BF_'+z],
                        result=s['BF_'+z],ratio=exp(dv),log_change=dv,jack_change=scatter(v),
                        flag=int(s['flag_'+z] or e['flag_'+z] or scatter(v)>.10)))
            for (case,reg,k),item in parts.items():
                if case=='gaia':continue
                ref=parts['gaia',reg,k]
                x=item['ln_over_null']-ref['ln_over_null']
                th.append(dict(**st,case=case,region=reg,which=k,prior=ref['prior'],before=ref['fraction'],
                   after=item['fraction'],over_null=exp(x),flag=int(item['flag']or ref['flag']),
                   gaia_ess=ref['ess'],joint_ess=item['ess'],span=ref['span'],near1=ref['near1'],
                   near3=ref['near3'],near10=ref['near10']))
        assert len(cats)==0
    for k,v in [('checks',checks),('models',plain),('change',changes),('regions',bands),('predictive',th)]:
        print(k,len(v))
        if not quick:summary('infrared_'+k,v)
    for r in plain:
        if r['case']=='plate' and r['vis']=='all':
            print(r['kind'],r['law'],r['matched'],*(round(r[k],5)for k in ('BF_A0','BF_B0','BF_BA','jack_BA')),
                    round(r.get('BF_bothA',0.),5),r['flag_BA'])
if __name__=='__main__':
    quick='--quick'in sys.argv
    tags=[('apHigh',8),('apBroad',8),('apAlt',6)]
    analyze(tags[:1]if quick else tags,quick)
