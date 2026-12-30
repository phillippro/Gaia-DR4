"""Reduce the resolved-primary, companion-centroid and RV fits.

Ill-defined comparisons with no legal mirror are reported through
the support table only. Convergence flags belong to the contrast,
so a single sparse A2 alternative cannot invalidate the B vs null row.
"""
from pair_views import *
BASELAB='key tag source code form spec mB method'
WS='host law matched'
META='nA nB paired nrv bflag plx plx_sys'
def fields(t):
    data={}
    for k in META.split():
        u={z[k] for z in t};assert len(u)==1
        data[k]=next(iter(u))
    return data
def score(a,key):
    ess=min(floats(a,key+'_ess'));peak=max(floats(a,key+'_peak'))
    values=floats(a,key)
    logvar=stdev(values)if len(values)>1 else 0.
    return {key+'_min':ess,key+'_max':peak,key+'_sd':logvar,
            key+'_flag':int(ess<100. or peak>.05 or logvar>.25)}
def summary_row(k,g,n,cell):
    assert len(g)<=n
    d=dict(**k,**fields(g),**repeated(g),observations=sum(floats(g,'used')))
    if not cell:
        join(d,g,'check axis_err equal',[max],['max'])
        d['accepted']=d['observations']/sum(floats(g,'draws'))
    keys=('null','A','B')if k['matched']=='1'else ('null','A','B','both')
    for u in keys:
        d.update(score(g,u))
        if not cell:
            qmid(d,g,' '.join(u+'_'+x for x in ('period','planet','m','amp','pA','ampA')))
    for a,b,lab in [('B','null','B0'),('A','null','A0'),('B','A','BA'),
               ('both','A','bothA'),('both','B','bothB'),('both','null','both0')]:
        if a not in keys:continue
        contrast(d,g,a,b,lab,'used')
        d['warn_'+lab]=int(len(g)!=n or d[a+'_flag']or d[b+'_flag']or d['se_'+lab]>.10)
    return d
def summarize(full):
    tags=[('hlMain',16,8,128),('hlOrder',8,4,32)]
    if full:tags.append(('hlPoint',16,4,64))
    if '--cal'in sys.argv:tags.extend([('hlCal',24,4,96),('hlCal23',12,4,48)])
    supp=[];orbit=[];tbs=[];c=[];peaks=[]
    for tag,num,reps,nrows in tags:
        pairs=rows(tag,'pair');s=rows(tag,'support');u=rows(tag,'joint')
        assert len(pairs)==4*num and len(s)==nrows,(tag,len(pairs),len(s))
        assert len(group(s,BASELAB+' rep'))==num
        for r in pairs:
            if r['key']=='w23':assert (int(r['nA']),int(r['nB']),int(r['paired']),int(r['nrv']))==(112,101,100,70)
            else:assert (int(r['nA']),int(r['nB']),int(r['paired']),int(r['nrv']))==(241,121,119,0)
        for a,lim in [('axis_err',1.e-6),('equal',1.e-6),('check',5.e-6)]:bound(s,a,lim)
        for k,g in labels(pairs,BASELAB+' mode ordering'):
            assert len(g)==reps
            x=dict(**k,**fields(g),**repeated(g))
            join(x,g,'used ess',[min],['min']);join(x,g,'peak',[max],['max'])
            x['sparse']=int(x['ess_min']<100 or x['peak_max']>.05)
            join(x,g,'below reversed stellar parity',[median,stdev],['mid','sd'])
            qmid(x,g,'vel ratio esc plx pB muE muN shift bmuE bmuN jB jA mass F m1 m2 period ecc')
            orbit.append(x)
        main=group([r for r in u if r['screen']=='base'],BASELAB+' '+WS+' rep')
        for k,g in labels(s,BASELAB+' '+WS):
            assert len(g)==reps
            y=dict(**k,**fields(g),**repeated(g))
            for field in 'draws accepted ordered guard8'.split():y[field]=int(sum(floats(g,field)))
            y['fraction']=y['accepted']/y['draws']
            y['empty']=int(y['accepted']==0)
            supp.append(y)
            for r in g:
                m=tuple(r[j]for j in (BASELAB+' '+WS+' rep').split())
                if int(r['accepted'])<8:
                    assert m not in main;continue
                assert m in main and all(int(t['used'])==int(r['accepted'])for t in main[m])
        for tab,ds,suffix,cell in [(tbs,u,' screen',False),(c,rows(tag,'cells'),' lo hi mlo mhi',True)]:
            for k,g in labels(ds,BASELAB+' '+WS+' doppler'+suffix):
                tab.append(summary_row(k,g,reps,cell))
        for k,g in labels(rows(tag,'top'),BASELAB+' '+WS+' doppler rep which'):
            if k['matched']=='1'and k['which']=='both':continue
            best=max(g,key=lambda z:float(z['weight']))
            assert 0.<float(best['weight'])<=1.000001
            peaks.append(best)
    summary('host_motion',orbit);summary('host_support',supp)
    summary('host_signal',tbs);summary('host_signal_cells',c);summary('host_dominant',peaks)
if __name__=='__main__':summarize('--full'in sys.argv)
