"""Summaries of finite-time survival in ε Indi and restricted mass searches."""
from robust_summary import *
from statistics import quantiles,mean,stdev
def piece(x,p):
    a=sorted(x);z=p*(len(a)-1);k=int(z)
    return a[k]+(z-k)*(a[min(k+1,len(a)-1)]-a[k])
def retention():
    g=stack('indi/retained/*.csv')
    d=stack('indi/retcheck/*.csv')
    assert all(int(t['same']) for t in d)
    assert max(floats(d,'arc_err'))<.001
    runs=group(read('results/indi_runs.csv'),'case law')
    odds={(r['case'],r['law']):r for r in read('results/indi_odds.csv')}
    results=[];cells=[];parts=[]
    for (case,model,years),u in group(g,'case model years').items():
        if len(u)!=1536:continue
        for r in u:
            assert int(r['keep'])==(r['status']=='pass')
            if r['keep']=='1':
                assert float(r['de'])<1.e-7 and float(r['dl'])<1.e-7
                assert max(float(r['da']),float(r['db']))<=.2
                if r['ensemble']=='posterior':assert r['arc_ok']=='1'
        key='A0' if model=='1' else 'B0'
        row=dict(case=case,model=model,years=years,comparison=key,
                host='Ba' if key=='A0' else 'Bb',bf=float(odds[case,'physical'][key]))
        q0=group(u,'ensemble')
        for name in ['posterior','prior','binary']:
            x=q0[name,]
            assert len(x)==512
            row[name+'_n']=len(x);row[name+'_passed']=int(sum(floats(x,'keep')))
            row[name]=row[name+'_passed']/len(x)
            for h in ['all','pro','retro']:
                for flip in ['all','0','1']:
                    sel=[r for r in x if (h=='all' or (float(r['cosmut'])>0.)==(h=='pro')) and flip in ('all',r['flip'])]
                    if not sel:continue
                    a=dict(case=case,model=model,host=row['host'],years=years,ensemble=name,orbit=h,flip=flip,
                        n=len(sel),rate=mean(floats(sel,'keep')))
                    for k in ['pass','escape','axis','unbound','encounter','peri']:a[k]=sum(r['status']==k for r in sel)
                    cells.append(a)
        # This changes the prior of the whole binary + satellite model to
        # one conditional on retention. It is not the model normalized
        # separately at every possible wide orbit.
        row['bf_retained']=row['bf']*row['posterior']/row['prior']
        keep=[r for r in q0['posterior',] if int(r['keep'])]
        x=[float(r['delta_log']) for r in keep]
        row['arc_median']=median(x)
        e=[exp(z-max(x)) for z in x]
        row['arc_ess']=sum(e)**2/sum(t*t for t in e)
        row['arc_peak']=max(e)/sum(e)
        row['ratio_arc']=exp(lse(x)-log(len(x)))
        row['bf_arc_raw']=row['bf_retained']*row['ratio_arc']
        for k in ['maxAL','maxrel','rmsAL','weighted','refit11','delta_log']:
            for p in [.05,.5,.9,.95]:
                row[k+('%02d'%round(p*100))]=piece(floats(keep,k),p)
        row['energy']=max(floats(keep,'de'));row['angular']=max(floats(keep,'dl'))
        split=[]
        for (rep,),v in group(u,'rep').items():
            # Each posterior integration has a distinct randomization of
            # both synthetic ensembles. Only use empirical replicate spread.
            z=group(v,'ensemble')
            fr={k[0]:mean(floats(d,'keep')) for k,d in z.items()}
            f,=[q for q in runs[case,'physical'] if q['rep']==rep]
            p0=float(f[key]);p1=p0*fr['posterior']/fr['prior']
            kin=floats([t for t in z['posterior',] if t['keep']=='1'],'delta_log')
            p2=p1*exp(lse(kin)-log(len(kin)))
            a=dict(case=case,model=model,rep=rep,bf=p0,bf_retained=p1,bf_arc_raw=p2,**fr)
            parts.append(a);split.append(a)
        row['arc_spread']=max(floats(split,'bf_arc_raw'))/min(floats(split,'bf_arc_raw'))
        row['flag_arc']=int(row['arc_ess']<150 or row['arc_peak']>.05 or row['arc_spread']>1.5)
        if not row['flag_arc']:row['bf_arc']=row['bf_arc_raw']
        row['ret_low']=min(floats(split,'bf_retained'));row['ret_high']=max(floats(split,'bf_retained'))
        results.append(row)
    summary('indi_survival',results);summary('indi_survival_split',cells);summary('indi_survival_runs',parts)
def masses():
    a=stack('indi/targets/indi_*.csv')
    r=[]
    for (key,j),g in group(a,'setting side').items():
        v=floats(g,'lnBF')
        if len(g)<(4 if g[0]['case']=='full' else 2):continue
        row=dict(setting=key,model=j,host='Ba' if j=='1' else 'Bb',repeat=len(v))
        row.update({k:g[0][k] for k in 'case lo hi law l h'.split()})
        # Form the ratio after averaging the evidence of each model.
        # Averaging independent estimates is a numerical operation.
        y=lse(floats(g,'lnZ'))-lse(floats(g,'null'))
        row.update(bf=exp(y),bf_min=exp(min(v)),bf_max=exp(max(v)),logBF=y,
                    logspan=max(v)-min(v),miness=min(floats(g,'ess')),
                    maxw=max(floats(g,'maxw')),maxerr=max(floats(g,'error')))
        for k in g[0]:
            if k.endswith(('05','16','50','84','95')):row[k]=median(floats(g,k))
        row['flag']=int(row['logspan']>log(2.) or row['miness']<200 or row['maxw']>.03)
        r.append(row)
    summary('indi_mass_direct',r)
if __name__=='__main__':
    retention()
    masses()
