"""Compare signed perturbations, with and without native profile integration.

Aggregate the ratio as a ratio of pooled Monte Carlo means at a common
sample selection, also reporting the individual-scramble variation.
The mass in a cell is the one on component 1. The mass of a physically
matched perturbation on component 2 usually differs.
"""
from pair_views import *
def catalogs():
    result=[]
    for case,n in [('exactBC',36),('exactTrial',12)]:
        a=rows(case,'test');assert len(a)==n
        bound(a,'verify',1.e-5);result.extend(a)
    summary('pixel_sanity',result)
    d=rows('visitFull','validate');assert len(d)==36
    a=rows('visitFull','rules');assert len(a)==24
    bound(d,'check',1.e-5);bound(d,'stored',1.e-5)
    summary('pixel_integration',d);summary('pixel_rules',a)
def trials(full):
    out=[];cells=[];w=[]
    for tag,expect,n in [('signalLocal',48,8),('signalNative',64,8),('tiltCheck',32,4),('tiltMain',32,8),
                         ('absLocal',48,8),('absNative',64,8),('absPrecise',32,8)]:
        x=rows(tag,'trial')
        if not full and len(x)<expect:continue
        assert len(x)==expect,(tag,len(x),expect)
        for key in 'match verify stored'.split():bound(x,key,1.e-6)
        if tag in ('tiltMain','tiltCheck','absNative','absPrecise'):
            h=rows(tag,'pilot')
            assert len(h)==expect//4
            w.extend(h)
        for kind,v,p,cols in [('total',x,out,''),('bin',rows(tag,'bands'),cells,' lo hi mlo mhi')]:
            for k,g in labels(v,'tag code form score law'+cols):
                a=g[0];t=kind=='total'
                r=dict(**k,**repeated(g,n if t else None),plx=a['plx'],nvisit=a['nvisit'],rule=a['rule'],
                       draws=int(a['count'])*int(a['repeat']),null=qpool(g,'none','n'))
                for left,right,name in [('B','none','B0'),('C','none','C0'),('mirror','none','copy0'),
                                         ('B','mirror','matched'),('B','C','BC')]:
                    contrast(r,g,left,right,name,'n')
                    if t:contrast(r,g,left+'_8',right+'_8',name+'_8')
                u=['none','B','C','mirror']
                join(r,g,' '.join(key+'_ess'for key in u),[min],['min'])
                join(r,g,' '.join(key+'_peak'for key in u),[max],['max'])
                r['sparse']=int(len(g)<n or any(r[key+'_ess_min']<100. or r[key+'_peak_max']>.05 for key in u))
                if t:
                    join(r,g,'match verify stored',[max],['max']);join(r,g,'pass5 pass8',[mean],['mean'])
                    for y in u:
                        qmid(r,g,' '.join(y+'_'+v for v in 'm mCopy amp P host hostC'.split()))
                    r['half_max']=max(abs(i) for y in u for i in floats(g,y+'_half'))
                    for y in ('B','C','mirror'):
                        ratio=[float(t0[y])-float(t0['none'])for t0 in g]
                        r[y+'_half_max']=max(abs(float(v[y+'_half'])-float(v['none_half']))for v in g)
                        r[y+'_mean_ratio']=mean(ratio)
                        r[y+'_sd_ratio']=stdev(ratio)
                p.append(r)
    summary('pixel_pilot',w);summary('pixel_signal',out);summary('pixel_cells',cells)
if __name__=='__main__':
    catalogs();trials('--full'in sys.argv)
