"""Satellite evidence conditional on the host parallax and common motion.

The profile over the assumed true distance is sampled, not bounded
between grid points. Separate broad reference contrasts from sparse
mass/period cells. Count unique orbit draws only once per profile.
"""
from pair_views import *
CORE='tag key spec mass pi0 nB flag sigma rank law'
ID=CORE+' plx delta'
def score(k,g,n,cell=False):
    a=floats(g,'ln')
    assert len(g)==len({r['rep']for r in g})==len({r['seed']for r in g})==n
    val=qpool(g,'ln','used' if cell else None)
    d=dict(**k,reps=n,total=sum(int(r['used' if cell else 'n'])for r in g),null=mean(floats(g,'null')),
           ln=val,BF=exp(val),se=stdev(a)/sqrt(n),lowBF=exp(min(a)),highBF=exp(max(a)))
    assert max(floats(g,'null'))-min(floats(g,'null'))<1.e-6
    d['half_max']=max(map(abs,floats(g,'half')))
    join(d,g,'ess',[min],['min']);join(d,g,'peak',[max],['max'])
    d['flag_B']=int(d['se']>.10 or d['ess_min']<100. or d['peak_max']>.05 or d['half_max']>.45)
    if not cell:
        qmid(d,g,'m ref_m P ref_P alpha ref_alpha')
        join(d,g,'check projection quadrature',[max],['max'])
        d['integral_warning']=int(d['quadrature_max']>.001)
    return d
def profile(full):
    p=[];cells=[]
    tags=[('condAB',36,6,29)]
    if full:tags+=[('condAlt',64,4,9),('condWide',116,4,9)]
    for tag,num,n,steps in tags:
        g=rows(tag,'stats')
        assert len(g)==num*steps*2,(tag,len(g))
        c=rows(tag,'cells')
        # The 5-9 and 5-13 bins coincide where B's mass cap is lower
        # than both endpoints. Collapse only exactly equal rows.
        c=list({tuple(z.values()):z for z in c}.values())
        if tag=='condWide'and '--fine'in sys.argv:
            hi=rows('condHigh','stats')
            assert len(hi)==216
            def merge(old,new,lab):
                index=ID+lab+' rep seed'
                index=index.replace('tag ','').split()
                name=lambda r:tuple(r[k] for k in index)
                updates={name(r):r for r in new}
                assert len(updates)==len(new)
                assert len([r for r in old if name(r)in updates])==len(updates)
                test=[dict(key=r['key'],rep=r['rep'],law=r['law'],delta=r['delta'],before=r['ln'],after=updates[name(r)]['ln'],
                       diff=float(updates[name(r)]['ln'])-float(r['ln']))for r in old if name(r)in updates]
                if not lab:summary('conditional_validation',test)
                return [updates.get(name(r),r)for r in old]
            g=merge(g,hi,'');c=merge(c,rows('condHigh','cells'),' low high lo hi')
        for k in ('check','projection'):bound(g,k,1.e-6)
        for k,t in labels(g,ID):p.append(score(k,t,n))
        assert set(r['key']for r in c)==set(r['key']for r in g)
        for k,t in labels(c,ID+' low high lo hi'):
            assert len(t)==n and all(int(r['used'])>63 for r in t)
            cells.append(score(k,t,n,True))
    summary('conditional_grid',p);summary('conditional_cells',cells)
    out=[]
    for k,g in labels(p,CORE):
        mid=[r for r in g if abs(float(r['delta']))<1.e-5]
        assert len(mid)==1
        q=mid[0].copy()
        for half,label in [(.5,'05'),(1.,'10'),(2.,'20'),(3.,'30')]:
            if max(floats(g,'delta'))<half:continue
            part=[u for u in g if abs(float(u['delta']))<=half]
            for a,fn in [('min',min),('max',max)]:
                x=fn(part,key=lambda u:u['BF'])
                q['BF'+label+'_'+a]=x['BF'];q['delta'+label+'_'+a]=x['delta']
            q['se'+label]=max(floats(part,'se'))
            q['flag'+label]=sum(x['flag_B']or x['integral_warning'] for x in part)
        out.append(q)
    if full:
        assert len(set(r['key']for r in out))==31
        assert not {r['key']for r in out}&{'w02','w22','w33'}
    summary('conditional_summary',out)
    print('distance integration alerts',sum(x['integral_warning']for x in p),'peak discrepancy',max(floats(p,'quadrature_max')))
def attitude(full):
    datasets=[('haMain',16,8),('haHold',12,4),('haOrder',4,4)]
    if full:datasets.append(('haCal',24,4))
    out=[]
    for tag,num,n in datasets:
        g=rows(tag,'pointing');assert len(g)==num*10
        bound(g,'reference',2.e-6);bound(g,'error',2.e-6)
        for k,t in labels(g,'key tag code form source nA nB nrv simultaneous law condition rho'):
            assert len(t)==n
            for r in t:
                assert float(r['min_cos'])>.9999 and float(r['max_sec'])<=9.
                assert abs(float(r['B'])-float(r['allB']))<1.e-7
                assert abs(float(r['gain']))<1.e-7
                if float(r['rho'])==0.:assert abs(float(r['null_change']))<1.e-7
            d=dict(**k,**repeated(t,n),draws=int(sum(floats(t,'draws'))))
            contrast(d,t,'B','null','B0')
            h=[dict(r,original=float(r['null'])-float(r['null_change']))for r in t]
            contrast(d,h,'null','original','pointing')
            join(d,t,'null_ess B_ess min_cos',[min],['min'])
            join(d,t,'reference max_sec error null_peak B_peak',[max],['max'])
            d['flag']=int(min(d['null_ess_min'],d['B_ess_min'])<100. or max(d['B_peak_max'],d['null_peak_max'])>.05 or d['se_B0']>.10)
            qmid(d,t,'pi j');out.append(d)
    summary('correlated_pointing',out)
    for k,t in labels(out,'key law'):
        print(k['key'],k['law'],len(t),min(floats(t,'BF_B0')),max(floats(t,'BF_B0')),sum(floats(t,'flag')))
if __name__=='__main__':
    if '--attitude'not in sys.argv:profile('--full'in sys.argv)
    if '--profile'not in sys.argv:attitude('--full'in sys.argv)
