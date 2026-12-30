"""Reduce orbital, source-assignment and held-out likelihoods."""
from robust_summary import *
from collections import Counter
from statistics import mean,stdev
def logavg(x):return lse(x)-log(len(x))
def avg(g,k):return logavg(floats(g,k))
def spread(g,k):
    v=floats(g,k);return max(v)-min(v)
def stats(r,g,keys):
    for k in keys.split():
        v=floats(g,k)
        if v:r[k]=median(v)
    return r
def quant(r,g,stems):
    return stats(r,g,' '.join(q+s for q in stems.split()for s in ('05','16','50','84','95')))
def qa(g):
    assert len(g)==len({r['seed']for r in g})
    r=dict(reps=len(g),N=sum(floats(g,'N')),least_ess=min(floats(g,'ess')),peak=max(floats(g,'peak')))
    for k in ('qr','rule','velocity','vel','null_test','low_grid','check'):
        v=floats(g,k)
        if v:r[k]=max(map(abs,v))
    return r
def data():
    t=read('cold/esovel/velocities.csv');met=read('cold/esovel/calibrations.csv')
    lamps=read('cold/spectra14/lamps.csv')
    assert len(lamps)==100
    skip={r['src'] for r in lamps if r['qc']=='FAILED' or float(r['wave_days'])>3.}
    assert len(skip)==8
    assert len(t)==196==len({r['src']for r in t})
    s=[r for r in t if r['key']=='w14']
    assert len(s)==137
    assert len(met)==21 and sum(float(r['wave_days'])>1. for r in met)==1
    assert sum(r['issue']=='stale'for r in s)==1 and Counter(r['issue']for r in s)['ccf']==2
    assert max(map(abs,floats(s,'ser_dt')))<.5
    assert sum(r['ser']!=''for r in s)==57
    out=[]
    for (k,a,m),g in sorted(group(t,'key cfg mask').items()):
        y=[r for r in g if not r['issue'] and r['src']not in skip]
        q=dict(key=k,stream=a,mask=m,n=len(g),drift_fail=sum(r['flag']=='FAILED'for r in g),stale=sum(r['issue']=='stale'for r in g),bad_ccf=sum(r['issue']=='ccf'for r in g),overlap=sum(bool(r['ser'])for r in g))
        q['rejected_lamp']=sum(r['src']in skip for r in g)
        if k in ('w14','w07'):q['primary']=len(y)
        join(q,g,'clock_delta check ser_dt bjd')
        join(q,y,'err rv snr fwhm bis')
        out.append(q)
    summary('rv_eso',out)
    out=[]
    for table in ('ESP','ESP_tell','NIR','Hlate'):
        d=read('cold/esovel/profiles_'+table+'.csv')
        for (k,),g in sorted(group(d,'label').items()):
            q=dict(instrument=table,profile=k,n=len(g),n_orders=g[0]['n'])
            for v in ('gauss','diff','affine','narrow'):
                x=list(map(abs,floats(g,v+'_res')))
                q[v+'_mad']=median(x);q[v+'_max']=max(x)
            out.append(q)
    summary('rv_ccf',out)
def orbits(key,stem):
    src=stack('cold/rvfield/orbit/'+key+'*.csv')
    out=[]
    for (k,),g in sorted(group(src,'model').items()):
        q=dict(key=key,model=k,n=g[0]['n'],sites=g[0]['sites'],**qa(g))
        q.update(logZ=avg(g,'logZ'),zero=avg(g,'zero'),over_zero=avg(g,'logZ')-avg(g,'zero'),Z_range=spread(g,'logZ'))
        q.update({k:g[0][k]for k in ('period_lo','period_hi','K_lo','K_hi','sigma_e','e_max','mass_ref')})
        quant(q,g,'P e K mmin asin')
        stats(q,g,' '.join(k for k in g[0]if k.startswith('sig_') and k.endswith('50')))
        q['flag']=int(q['Z_range']>.20 or q['peak']>.01 or q['least_ess']<200 or q['rule']>.001)
        out.append(q)
    if key=='w14':
        assert len(src)==sum(10 if r['model']in ('base','check')else 4 for r in out) and len(out)>=57
        assert {r['model']for r in out if r['flag']}=={'check_magbroad'}
        assert next(q['n']for q in out if q['model']=='check')=='150'
        assert next(q['n']for q in out if q['model']=='base')=='153'
    summary(stem+'_rv',out)
def short():
    D=stack('cold/rvfield/fit/sig_w14*.csv')
    clock=stack('cold/rvfield/fitclock/sig_w14*.csv')
    original={(r['model'],r['rep'],r['prior']):r for r in D if r['timing']=='main'}
    for a in clock:
        if a['timing']=='main':
            b=original[(a['model'],a['rep'],a['prior'])]
            assert abs(float(a['logb'])-float(b['logb']))<1.e-9
        else:D.append(a)
    out=[]
    for (case,k,w),g in sorted(group(D,'model timing prior').items()):
        q=dict(model=case,timing=k,width=w,n=g[0]['nRV'],unstable=int(case=='check_magbroad'),**qa(g))
        assert len(g)==(10 if case in ('check','base')else 4)
        q.update(logb=avg(g,'logb'),bf=exp(avg(g,'logb')),spread=spread(g,'logb'))
        q['unstable']=int(q['unstable'] or q['spread']>.20 or q['least_ess']<200 or q['peak']>.03)
        stats(q,g,'signedMean signedSD signedP signedESS mass1 mass3 mass5 mass10')
        quant(q,g,'K earth proxy_uas Khat')
        for name in g[0]:
            if name.startswith('fixed')or name in ('opposite','free2')and w=='1.0':
                if floats(g,name):q[name]=avg(g,name)
        out.append(q)
    summary('hip54597_transit_rv',out)
    s=stack('cold/rvfield/fit/per_w14*.csv')
    out=[]
    for (case,k),g in sorted(group(s,'model site').items()):
        row=dict(model=case,site=k,n=g[0]['n'],logb=avg(g,'logb'),reps=len(g))
        stats(row,g,'Kscore curvature fraction pplus');out.append(row)
    summary('hip54597_instruments',out)
def combine(g):
    # Average the joint integrals, keeping the link with each velocity
    # normalizer before forming conditional sky likelihoods.
    y=avg(g,'logRV')
    za=lambda k:logavg([float(r['logRV'])+float(r[k])for r in g])-y
    z=za('logz');s=za('logswap');b=za('logzero')
    r=dict(**qa(g),logrv=y,sky=z,swap=s,unperturbed=b,log_joint=z+y,A_null=z-b,A_swap=z-s,swap_null=s-b,
               scatter=spread(g,'over_zero'),sd=stdev(floats(g,'over_zero'))if len(g)>1 else 0.,
               min_swap=min(floats(g,'ess_swap')),peak_swap=max(floats(g,'peak_swap')))
    stats(r,g,'nA nB nH acc massgt1 massgt2 massgt3 massgt5 massgt10 massgt13 retronorth')
    quant(r,g,'period K e i_north cos node_east alpha mass star pi ja jb chi')
    r['flag']=int(r['least_ess']<200 or r['peak']>.03 or r['scatter']>.25 or r['peak_swap']>.05 or r['qr']>2.e-5 or r['low_grid']>.003)
    return r
def joint(key,stem):
    d=stack('cold/rvfield/aligned/'+key+'*.csv')
    out=[]
    for (a,b,c),g in sorted(group(d,'frame rv term').items()):
        q=combine(g)
        out.append(dict(key=key,frame=a,rv=b,term=c,**q))
    if key=='w14':
        assert len(d)==sum(10 if r['frame']=='orbitacc' and r['rv']in ('check','base')else 4 for r in out)
        assert len(out)>=172
        assert not any(t['flag']for t in out if t['term']=='primary')
    summary(stem+'_astrometry',out)
    return out
def heldout(key,stem,full,case='base'):
    path='cold/rvfield/'+('cv'if case=='base'else 'cvcheck')+'/'
    src=stack(path+key+'*.csv')
    assert len(src)==720 and all(r['rv']==case for r in src)
    d=[r for r in src if r['term']=='primary']
    F={r['frame']:r for r in full if r['term']=='primary'and r['rv']==case}
    rows=[]
    g=group(d,'frame')
    for prefix in ('block','spaced'):
        ids=read(path+'groups_'+key+'_'+prefix+'.csv')
        assert len({r['transit_id']for r in ids})==len(ids)==F['orbitacc']['nA']
        for label in ('orbitacc','low','floor','default','nohip','accel'):
            for j in range(5):
                train=g[(prefix+str(j)+'_'+label,)]
                assert len(train)==3
                a=F[label];b=combine(train)
                held=[r for r in ids if int(r['fold'])==j]
                assert len(held)==a['nA']-b['nA'] and a['nB']==b['nB'] and a['nH']==b['nH']
                times=floats(held,'t')
                assert b['flag']==0
                row=dict(key=key,plan=prefix,frame=label,fold=j,held=len(held),first=min(times),last=max(times),
                         A=a['log_joint']-b['log_joint'],zero=(a['unperturbed']+a['logrv'])-(b['unperturbed']+b['logrv']),
                         A_null=a['A_null']-b['A_null'],A_swap=a['A_swap']-b['A_swap'],full_ess=a['least_ess'],train_ess=b['least_ess'],
                         range_full=a['scatter'],range_train=b['scatter'],train_mass=b['mass50'])
                assert abs(row['A']-row['zero']-row['A_null'])<1.e-6
                rows.append(row)
    summary(stem+'_holdout',rows)
    out=[]
    for (p,f),g0 in sorted(group(rows,'plan frame').items()):
        a=F[f];r=dict(key=key,plan=p,frame=f,n=sum(q['held']for q in g0),wins=sum(q['A_null']>0 for q in g0))
        for k in ['A','zero','A_null','A_swap']:r[k]=sum(q[k]for q in g0)
        r['smallest']=min(q['A_null']for q in g0)
        out.append(r)
    summary(stem+'_prediction',out)
if __name__=='__main__':
    data();orbits('w14','hip54597');short()
    full=joint('w14','hip54597')
    heldout('w14','hip54597',full)
    heldout('w14','hip54597_clean',full,'check')
