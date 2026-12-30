"""TESS replication, conditional timings and spatial identification.
Print measured losses in ppm of A (all pixel sums) or ppm of aperture.
"""
from robust_summary import *
from statistics import stdev
from collections import Counter
def combined(g,k):
    x=floats(g,k)
    assert len(x)==len(g)
    return lse(x)-log(len(x))
def inputs():
    files=read('cold/trio/files.csv')
    assert len(files)==20==len({s['sha256']for s in files})
    assert all(int(s['verified'] or '0')>0 for s in files if not s['file'].endswith(('.xml','_dvt.fits')))
    prf=read('cold/trio/prf.csv')
    assert len(prf)==20 and len({s['sha256']for s in prf})==18
    assert all(abs(sum(floats(q,'coef'))-1.)<1.e-9 for q in group(prf,'seg').values())
    events=stack('cold/trio/event_*.csv')
    D=stack('cold/trio/pulse_*.csv')
    assert len(D)==144
    for (clock,channel,model),g in group(events,'clock channel model').items():
        assert len(set(a['orbit']for a in g))==len(g)
        sel=[s for s in D if (s['clock'],s['channel'],s['model'])==(clock,channel,model)]
        late={'90','100'}if clock=='65'else {'100'}
        for s in sel:
            if s['subset'] not in ('independent','training'):continue
            part=[a for a in g if (a['sector'] in late)==(s['subset']=='independent')]
            assert len(part)==int(s['n'])
            w=[float(a['error'])**-2 for a in part]
            est=sum(x*y for x,y in zip(w,floats(part,'depth')))/sum(w)
            assert abs(est-float(s['depth']))<1.e-6
    for r in D:
        r['se_conservative']=max(float(r[k])for k in ('sig','scatter_se','phaseError'))
    summary('toi_repeat',D)
    summary('toi_events',[r for r in events if r['clock']=='65'and r['model']=='main'])
    summary('toi_data',read('cold/trio/times.csv'))
    summary('toi_pipeline',read('cold/trio/dv.csv'))
def timings():
    A=[r for r in stack('cold/trio/shape/*.csv')if r['mode']!='trial']
    assert len(A)==48*7+10*8,len(A)
    x=[]
    for (m,s,t,w),g in sorted(group(A,'mode subset groups width').items()):
        assert len(g)==(10 if m in ('main','sap')else 4)
        out=dict(mode=m,subset=s,groups=t,width=w,reps=len(g),n=g[0]['N'],ess_min=min(floats(g,'ess')),peak=max(floats(g,'peak')),events=g[0]['events'])
        n=combined(g,'gain')
        y=combined(g,'ref')
        out.update(gain=n,extra=n-y,gain_range=max(floats(g,'gain'))-min(floats(g,'gain')),gain_sd=stdev(floats(g,'gain')))
        for v in ('btjd','period','duration','ingress','dep0','dep1','dep2','dep3','dep4','change','latestChange'):
            for p in ('05','16','50','84','95'):
                k=v+p;series=floats(g,k)
                if series:out[k]=median(series)
        if m=='main'and t=='common'and w=='300.0'and s=='all':
            b=read('cold/trio/clock.csv')[0]
            assert abs(float(b['P'])-out['period50'])<1.e-10
            assert abs(float(b['duration'])*24-out['duration50'])<1.e-9
            assert out['ess_min']>1000.
            print('timing',*[round(out[k],8)for k in ('btjd50','period50','duration50','dep050','gain_range')])
        x.append(out)
    summary('toi_shape',x)
def sources():
    a='cold/trio/located/'
    t=stack(a+'sources_*.csv')
    assert len(t)==32*13*4
    b=stack(a+'map*.csv')
    assert len(b)==32
    s=stack(a+'contrast*.csv')
    assert len(s)==6*2*3*6*4
    x=stack(a+'core*.csv')
    scans=stack('cold/trio/imcheck/scan*.csv');assert len(scans)==60
    meta=[];om=[];amp=[]
    for row in b:
        field={k:row[k]for k in ('tag','clock','opt')}
        lab='_'.join(field.values())
        loo=read(a+'loo_'+lab+'.csv')
        om.append(join(dict(**field,n=len(loo)),loo,'loss vsB vsC vsD'))
        pos=read(a+'positions_'+lab+'.csv')
        assert len(loo)==sum(int(v['events'])for v in pos)
        meta.extend([{**v,**field}for v in pos])
        amp.extend([{**v,**field}for v in loo])
    allB=[r for r in t if r['host']=='B'and r['subset']=='all']
    assert min(floats(allB,'rel'))>0.
    summary('toi_sources',t)
    summary('toi_map',b)
    summary('toi_camera',meta)
    summary('toi_omit',om)
    summary('toi_omit_events',amp)
    summary('toi_pixel',scans)
    summary('toi_apertures',x)
    summary('toi_neighbours',s)
    checks=[]
    for (tag,c,subset),g in group([r for r in s if r['host']=='B'and float(r['width'])==300.],'tag clock subset').items():
        sectors={'early':{9,36,63},'late':{90,100},'all':{9,36,63,90,100}}[subset]
        assert len(g)==1
        v=[r for r in x if (r['tag'],r['clock'])==(tag,c)and int(r['seg'])in sectors]
        w=[float(a['err'])**-2 for a in v]
        assert len(w)==len(sectors)
        bse=sqrt(sum((a*b)**2 for a,b in zip(w,floats(v,'Bstd'))))/sum(w)
        r=g[0]
        assert abs(sum(a*b for a,b in zip(w,floats(v,'Bcore')))/sum(w)-float(r['Bcore']))<1.e-6
        chk={k:v for k,v in r.items()if k not in ('width','host','east','north','se','est')}
        chk['B_se_fixed_weights']=bse;chk['testB']=float(r['contrast'])/max(float(r['offse']),float(r['bootse']))
        checks.append(chk)
        if tag=='main' and c=='0'and subset=='all':
            print('core',*[round(float(chk[k]),3)for k in ('Bcore','B_se_fixed_weights','expectA','expectB','testB')])
    summary('toi_contrast',checks)
if __name__=='__main__':
    inputs();timings();sources()
