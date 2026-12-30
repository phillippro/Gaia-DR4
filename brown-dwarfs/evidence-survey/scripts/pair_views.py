"""Summarize resolved Gaia windows and the G 124-62 assignment tests.

Use one weight per independent scramble. Average likelihoods before
taking logarithms. For a mass or period subset, reweight the conditional
means by the number of accepted draws. This uses the same prior support
on both sides of every paired comparison.
"""
from bright_view import *
from statistics import stdev,mean
W='cold/windows/'
def rows(tag,what):
    return stack(W+tag+'/'+what+'_*csv')
def bound(g,k,t):
    x=floats(g,k)
    assert len(x)==len(g) and max(map(abs,x))<t,(k,len(x),max(map(abs,x),default=None))
def qpool(x,k,count=None):
    if not count:return avg(x,k)
    z=[log(float(r[count])) for r in x]
    return lse([float(r[k])+a for r,a in zip(x,z)])-lse(z)
def contrast(d,g,k,b,label,wt=None):
    a=[float(r[k])-float(r[b]) for r in g]
    u=qpool(g,k,wt)-qpool(g,b,wt)
    d.update({'ln_'+label:u,'BF_'+label:exp(u),'se_'+label:stdev(a)/sqrt(len(a)) if len(a)>1 else '',
            'min_'+label:min(a),'max_'+label:max(a)})
def repeated(g,n=None):
    assert len({r['rep']for r in g})==len(g)
    if n:assert len(g)==n
    if 'seed'in g[0]:assert len({r['seed']for r in g})==len(g)
    return dict(reps=len(g),total=sum(int(r['n']) for r in g))
def qmid(d,g,parts):
    for k in parts.split():
        for q in ('05','16','50','84','95'):
            v=floats(g,k+q)
            if v:
                d[k+q]=median(v)
                if q=='50':d[k+'50_sd']=stdev(v)if len(v)>1 else 0.
    return d
def geometry():
    out=[]
    for tag,k,n in [('pairGrid','w02',9),('pairFlag','w02',9),('j2Grid','w22',7)]:
        v=rows(tag,'blind');u=group(rows(tag,'visits'),'model sample')
        assert len(v)==15*n
        bound(v,'profile_check',1.e-7)
        for r in v:
            p=u[r['model'],r['sample']]
            assert len(p)>=int(r['n'])
            assert int(r['dim'])in (2,4,6)
            out.append(dict(key=k,source=tag,**r))
    summary('resolved_blind',out)
    t=[];track=[]
    for tag,n in [('fitPix',3),('fitExtra',19),('j2Pix',16),('ab02',12),('ab22',16)]:
        data=rows(tag,'estimate');assert len(data)==n
        bound(data,'qr',2.e-5)
        g=group(rows(tag,'visitfit'),'model')
        for r in data:
            a=g[r['model'],]
            assert len(a)==int(r['n'])==len({x['tid']for x in a})
            assert int(r['nccd'])==sum(int(x['n'])for x in a)
            t.append(dict(source=tag,origin=int(tag.startswith('ab')),**r))
            if r['model']in ('field_strip_origin','field_strip_curve_origin'):
                for v in a:track.append(dict(key=r['key'],**v))
    assert len(t)==66
    summary('resolved_pixels',t)
    summary('resolved_visits',track)
    cur=rows('metMain','curvature')
    assert len(cur)==36
    summary('resolved_curvature',cur)
    d=rows('metMain','distance');assert len(d)==2628
    z=[]
    for lab,a in labels(d,'model gn scale refit'):
        x=[abs(f)for f in floats(a,'discrepancy')]
        lost=[r for r in a if not isfinite(float(r["discrepancy"]))]
        assert all((r["model"],r["gn"],r["scale"],r["rep"],r["refit"])==("field_strip_equal","0","12.0","2","0") for r in lost)
        z.append(dict(**lab,n=len(a),invalid=len(lost),median_abs=median(x),max_abs=max(x),max_gradient=max(floats(a,'fiterr'))))
    summary('resolved_nonlin',z)
def integrated(full):
    s=[];b=[]
    groups=[('pixMain',56),('pixForm',360),('pixAlt',400),('absBC',40)]
    if full:groups.extend([('absForms',270),('absSub',36)])
    for name,n in groups:
        g=rows(name,'score')
        assert len(g)==n,(name,len(g),n)
        bound(g,'verify',2.e-6);bound(g,'quad',1.e-4)
        for k,x in labels(g,'tag model form source law site'):
            d=dict(**k,**repeated(x),nvisits=x[0]['nobs'],scale=x[0]['noise'])
            assert len(x)==(6 if name in ('absForms','absSub')else 8)
            d['excluded']=sum(int(r.get('rejected',0))for r in x)
            contrast(d,x,'ln','same','paired')
            contrast(d,x,'ln','base','unconditional')
            if k['law']!='base':
                for t in ('image','without','L8','lift'):
                    contrast(d,x,t,'base',t)
            join(d,x,'pass5 ess outer_ess prior_outer q_min',[min],['min'])
            join(d,x,'verify quad peak outer_peak jedge half',[max],['max'])
            qmid(d,x,'jbase periodBC massBC F E N pmE pmN sep pa area ecc mass period alpha guard')
            s.append(d)
        for k,a in labels(rows(name,'bands'),'tag model form source law site lo hi mlo mhi'):
            d=dict(**k,**repeated(a));contrast(d,a,'ln','base','paired','n')
            join(d,a,'ess0 ess1',[min],['min']);join(d,a,'peak',[max],['max'])
            d['low_support']=int(min(d['ess0_min'],d['ess1_min'])<100 or d['peak_max']>.05 or len(a)<4)
            b.append(d)
    summary('resolved_signal',s)
    summary('resolved_signal_cells',b)
def matched():
    out=[];cells=[];power=[]
    for tag in ('pair','abs'):
        for key,f,goal in [('copy','',out),('bins',' p1 p2 m1 m2',cells)]:
            rows1=rows(tag+'Copy',key)
            if not f:
                bound(rows1,'verify',1.e-7);bound(rows1,'control',1.e-7)
                assert len(rows1)==16
            for k,a in labels(rows1,'model form law'+f):
                d=dict(**k,**repeated(a))
                for n,p,lab in [('B','C','BC'),('B','base','B0'),('C','base','C0'),('rb','rc','relBC'),('rb','relative','rel0')]:
                    contrast(d,a,n,p,lab,'n' if f else None)
                assert abs(d['ln_relBC'])<1.e-7
                if f:
                    join(d,a,'ess_base ess_B ess_C ess_relative',[min],['min'])
                    d['low_support']=int(min(d['ess_B_min'],d['ess_C_min'])<100 or len(a)<4)
                else:
                    join(d,a,'base_ess B_ess C_ess B_outer_ess C_outer_ess pass5',[min],['min'])
                    join(d,a,'verify control base_peak B_peak C_peak',[max],['max'])
                    join(d,a,'B_odds10 C_odds10 B_favB C_favB',[median],['mid'])
                    for lab in ('B','C'):qmid(d,a,' '.join(lab+'_'+t for t in 'mass mC alpha diff'.split()))
                goal.append(d)
        x=rows(tag+'Power','ideal')
        assert len(x)==2304 and all(.5<=p<=1. for p in floats(x,'correct'))
        for k,g in labels(x,'model form noise period host kind'):
            assert len(g)==6
            a=sorted(g,key=lambda r:float(r['mp']))
            assert floats(a,'correct')==sorted(floats(a,'correct'))
            power.extend(a)
    summary('resolved_mirror',out)
    summary('resolved_mirror_cells',cells)
    summary('resolved_oracle',power)
if __name__=='__main__':
    geometry();integrated('--full'in sys.argv);matched()
