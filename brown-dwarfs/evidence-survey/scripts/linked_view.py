"""Check J1316 assignment and constrained frequency experiments.

The two faint labels index directions in the fitted image orbit. The
same two wide components, not extra observations, enter the independent,
photocentre-matched and internal-separation-matched comparisons.
"""
from pair_views import *
def ratio(d,g,left,right,label,details):
    contrast(d,g,left,right,label,'used')
    if details:
        d['half_'+label]=max(abs(float(r[left+'_half'])-float(r[right+'_half']))for r in g)
def support(z,g,cols,n):
    assert len({r['rep']for r in g})==len(g)
    assert len({r['seed']for r in g})==len(g)
    z.update(reps=len(g),used=sum(floats(g,'used')),nominal=sum(float(r['N'])*float(r['repeat'])for r in g))
    z['min_ess']=min(min(floats(g,k+'_ess'))for k in cols)
    z['max_peak']=max(max(floats(g,k+'_peak'))for k in cols)
    z['sparse']=int(z['min_ess']<100. or z['max_peak']>.05 or len(g)<n)
def primary(catalog=(('eqMain',768,8),('eqNoise',128,4)),prefix='linked'):
    out=[];cells=[]
    for tag,count,n in catalog:
        h=rows(tag,'signals');assert len(h)==count
        for k in 'mirror_err test posterior_check'.split():bound(h,k,1.e-6)
        for x,add,tab in [(h,'',out),(rows(tag,'cells'),' lo hi mlo mhi',cells)]:
            for k,g in labels(x,'tag component primary law rho sys model limit'+add):
                if not add:assert len(g)==n
                z=k.copy()
                opt={'independent':['A','both'],'inside':['other'],'photocentre':['equal'],'Bonly':[]}[k['model']]
                cols=['none','B']+opt
                support(z,g,cols,n)
                join(z,g,'mirror_err test posterior_check',[max],['max'])
                ratio(z,g,'B','none','B0',not add)
                if opt:
                    a=opt[0]
                    ratio(z,g,a,'none','alternative0',not add)
                    ratio(z,g,'B',a,'B_alt',not add)
                    if a=='A':
                        ratio(z,g,'both','A','both_A',not add)
                        ratio(z,g,'both','B','both_B',not add)
                        ratio(z,g,'both','none','both0',not add)
                if not add:
                    join(z,g,'accept',[mean],['mean'])
                    for j in cols:
                        qmid(z,g,' '.join(j+'_'+v for v in 'm mEq P amp ampEq mA Pa'.split()))
                tab.append(z)
    summary(prefix+'_signal',out);summary(prefix+'_cells',cells)
def mass(full,tag='eqMass',prefix='linked'):
    a=rows(tag,'restrict')
    v=rows(tag,'dominant')
    if full:assert len(a)==768 and len(v)==4096
    for t in (a,v):bound(t,'replay',1.e-7)
    bound(v,'verify',1.e-5)
    y=[]
    for k,g in labels(a,'component primary law model lim'):
        if full:assert len(g)==8
        z=k.copy()
        support(z,g,['none','B','alternative'],8)
        for l,r,q in [('B','none','B0'),('alternative','none','A0'),('B','alternative','BA')]:
            ratio(z,g,l,r,q,True)
        for j in ('B','alternative'):
            qmid(z,g,' '.join(j+'_'+t for t in 'P mA mB amp'.split()))
        y.append(z)
    d=[]
    for k,g in labels(v,'component primary law model lim rep'):
        assert len(g)==16
        t,=[r for r in g if r['rank']=='1']
        h=floats(g,'difference')
        d.append({**t,'top16_weight':sum(floats(g,'weight')),'largest_error':max(map(abs,h)),
                  'median_error':median(map(abs,h))})
    summary(prefix+'_mass',y);summary(prefix+'_dominant',d)
def scan(full):
    g=rows('sMain','global');x=rows('sMain','top')
    assert len(g)==56 and len(x)==336
    bound(g,'verify',2.e-4)
    for r in g:
        assert int(r['dof'])==int(r['rank_full'])
        assert abs(float(r['tail'])-(int(r['exceed'])+1.)/(int(r['reps'])+1.))<1.e-12
    summary('arc_global',g);summary('arc_peaks',x)
    if full:
        u=[]
        for tag,n in [('capA',24),('capB',72)]:
            y=rows(tag,'limit');assert len(y)==n
            bound(y,'verify',1.e-9);bound(y,'maxgap',1.1e-6)
            assert all(float(q['power'])<=float(q['free'])+2.e-6 and float(q['axis'])<=float(q['cap'])+1.e-7 and float(q['maxmass'])+1.e-6>=float(q['mass'])for q in y)
            u.extend(y)
        summary('arc_cap',u)
if __name__=='__main__':
    full='--full'in sys.argv
    primary();mass(full);scan(full)
