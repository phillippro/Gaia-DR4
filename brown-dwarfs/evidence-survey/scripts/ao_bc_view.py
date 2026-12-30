"""Physical G 124-62 BC orbit, Gaia response, blind predictions and controls.

The posterior quantiles for the relative orbit use all draws on the
compute node. For the epoch-response runs only, the displayed quantiles
are medians of independently estimated quantiles. All reported likelihood
ratios are formed after averaging linear integrals in each cell.
"""
from robust_summary import *
from statistics import mean,stdev
from collections import Counter
A='cold/ao/'
def lv(v):return lse(v)-log(len(v))
def l(g,k):return lv(floats(g,k))
def combine(g,key='ln'):
    y=floats(g,key);assert len(y)==len(g)
    t=lv(y)
    w=[exp(r-t)/len(y)for r in y]
    return dict(nrun=len(y),estimate=t,spread=max(y)-min(y),
          pooled=1./sum(p*p/float(u['ess'])for p,u in zip(w,g)),top=max(p*float(u['peak'])for p,u in zip(w,g)),
          miness=min(floats(g,'ess')),half=max(floats(g,'half')or[0.]))
def quantiles(d,g,columns):
    for k in columns.split():
        for s in ('05','16','50','84','95'):
            if floats(g,k+s):d[k+s]=median(floats(g,k+s))
    return d
def cameras():
    z=read(A+'bc_epoch.csv');assert len(z)==10
    g=read(A+'bc_cam.csv')
    assert sum(int(q['n'])for q in g if int(q['use']))==41
    assert sum(int(q['use'])for q in g)==9 and all(int(r['dm_pos'])>int(r['n'])/2 for r in z[:-1])
    summary('bc_epochs',z);summary('bc_filters',g)
    # Re-group the archives without using filtered frames twice.
    cams=stack(A+'raw_w02*.csv')
    assert len(cams)==26+33+168 and len(set(q['hash']for q in cams))==len(cams)
    track=stack(A+'motion/check_*.csv');assert len(track)==34
    probes=stack(A+'motion/BC*.csv')
    assert max(floats(probes,'qr'))<1.e-6
    assert len(probes)==152
    cells=group(probes,'mode prior')
    for q in track:
        v=cells[q['mode'],q['prior']]
        z0=combine(v,'logz')
        assert abs(float(q['ess'])-z0['pooled'])<1.e-3
        for k in 'line quad cubic'.split():
            assert max(floats(v,'ln_'+k))-min(floats(v,'ln_'+k))<1.e-7
            q['dln_'+k]=z0['estimate']-float(v[0]['ln_'+k])
        q.update(z0)
        q['warning']=int(z0['spread']>.15 or z0['top']>.05 or z0['pooled']<500.)
    summary('bc_orbit',track)
    forecast=stack(A+'motion/forecast_*.csv')
    assert len(forecast)==14*len(track)
    summary('bc_position',forecast)
def byangle():
    d=[r for r in read(A+'along.csv')if r['env1']]
    out=[]
    for q in d:
        assert q['delta']and q['envResidual']
        x=abs(float(q['delta']));q['bin']=str(int(x//100))
    fields='key body used blend multi bin'
    for t,r in sorted(group(d,fields).items()):
        phase=100*int(t[-1]);ratio=[float(x['envResidual'])/float(x['delta'])for x in r]
        s=dict(**dict(zip(fields.split(),t)),lo=phase,hi=phase+100,count=len(r),dm=r[0]['dm'],
            separation=median(map(abs,floats(r,'delta'))),shift=median(map(abs,floats(r,'envResidual'))),
            fraction=median(ratio),predicted=1./(1.+10.**(.4*float(r[0]['dm']))))
        out.append(s)
    summary('bc_scan_bins',out)
def response():
    d=stack(A+'response/AS*.csv')
    g=[q for q in d if q['tag']!='ASpilot']
    assert len(g)==(8+24)*11+20*7
    assert max(floats(g,'qr'))<1.e-5
    out=[]
    fields='tag source setup'
    for t,v in sorted(group(g,fields).items()):
        ref=group(v,'code')
        for (name,),s in ref.items():
            p=ref[('primary',)]
            a=dict(**dict(zip(fields.split(),t)),code=name,nobs=s[0]['nobs'],**combine(s,'lnin'))
            a['ln_vs_one']=l(s,'lnin')-l(p,'lnin')
            a['ln_vs_mixed']=l(s,'lnin')-l(ref['constant',],'lnin')
            if s[0].get('lnextra'):
                # Extra, non-AGIS visits do not train any of the main fits.
                a['extra_lpd']=l(s,'lnextra')-a['estimate']
                a['extra_vs_one']=a['extra_lpd']-l(p,'lnextra')+l(p,'lnin')
                gains=[]
                for i in range(5):
                    w='lnomit'+str(i)
                    if not s[0].get(w):continue
                    a['cv'+str(i)]=a['ln_vs_one']-l(s,w)+l(p,w)
                    gains.append(a['cv'+str(i)])
                a.update(blocks=len(gains),better=sum(x>0. for x in gains),total_cv_gain=sum(gains))
            a['warning']=int(a['top']>.03 or a['spread']>.25 or a['pooled']<500)
            quantiles(a,s,'extra beta frac width sharpness taper')
            out.append(a)
    summary('bc_response',out)
    print('AL',[(r['code'],round(r['ln_vs_one'],3),round(r['extra50'],3),r.get('better')) for r in out if r['tag']=='ASmain'])
def posterior():
    raw=stack(A+'response/post/pm_pmMain*.csv')
    scans=stack(A+'response/post/scans_pmMain*.csv')
    assert len({(e['setup'],e['rep'],e['code'])for e in raw})==32
    out=[]
    for (code,setting),g in sorted(group([q for q in raw if q['fold']=='in'],'code setup').items()):
        assert len(g)==4
        a=dict(key='w02',code=code,setup=setting,nobs=g[0]['nobs'],**combine(g))
        quantiles(a,g,'muE muN pmBE pmBN pmCE pmCN relE relN parallax jitter F beta')
        out.append(a)
    summary('bc_motion',out)
    view=[]
    for (code,setting,fold,transit),g in sorted(group(scans,'code setup fold transit').items()):
        assert len(g)==4
        a={k:g[0][k]for k in 'key code setup fold transit t multi blend agis use sigma'.split()}
        quantiles(a,g,'res delta fraction change')
        a.update(lpd=l(g,'lpd'),z=median(floats(g,'z')))
        view.append(a)
    summary('bc_scans',view)
    tests=[]
    for (code,setting),g in sorted(group(view,'code setup').items()):
        for label in ('included','blocked','excluded'):
            q=[r for r in g if ('included'if r['use']=='1'else 'excluded')==label and r['fold']=='in'] if label!='blocked' else [r for r in g if r['fold']!='in']
            stats=dict(code=code,setup=setting,label=label,n=len(q),over3=sum(abs(r['z'])>3. for r in q),
              mad=median(map(abs,floats(q,'res50'))),rms=sqrt(mean(x*x for x in floats(q,'res50'))),
              mean_lpd=mean(floats(q,'lpd')))
            tests.append(stats)
    summary('bc_prediction',tests)
def short():
    g=stack(A+'inner/inner_sh[CTM]*.csv')
    checks=len(set(q['seed']for q in g))
    assert checks==32+40+24,checks
    assert max(floats(g,'verify'))<1.e-5
    out=[];bands=[]
    fields='tag source setup code scale site'
    for name,v in sorted(group(g,fields).items()):
        a=dict(**dict(zip(fields.split(),name)),nobs=v[0]['nobs'],**combine(v))
        a.update(trials=sum(int(r['n'])for r in v),base=l(v,'base'),ratio=exp(a['estimate']-l(v,'base')),
           matched=exp(a['estimate']-l(v,'base_valid')),no_cut=exp(l(v,'full')-l(v,'base')),
           support=mean(floats(v,'support')),min_outer=min(floats(v,'outer_ess')))
        pairs=[float(r['ln'])-float(r['base'])for r in v]
        a.update(low=exp(min(pairs)),high=exp(max(pairs)),sd_log=stdev(pairs),warning=int(a['pooled']<500 or a['top']>.02 or a['spread']>.2))
        if name[-2]!='none':
            a.update(ignore_images=exp(l(v,'withoutImageUpdate')-l(v,'base')),cut8=exp(l(v,'joint8')-l(v,'base')),
                only_images=exp(l(v,'imageOnly')-l(v,'base')))
            quantiles(a,v,'alpha mass period guard')
        out.append(a)
    summary('bc_short',out)
    bins=stack(A+'inner/bands_shCore*.csv')
    fields+=' lo hi mlo mhi'
    for name,v in sorted(group(bins,fields).items()):
        y=dict(**dict(zip(fields.split(),name)))
        y.update(ratio=exp(l(v,'ln')-l(v,'base')),num=sum(floats(v,'n')),reps=len(v),
          miness=min(floats(v,'ess0')+floats(v,'ess1')),peak=max(floats(v,'peak')))
        y['warning']=int(y['miness']<50 or y['peak']>.1 or len(v)<8)
        bands.append(y)
    summary('bc_short_cells',bands)
    print('short',[(q['setup'],q['site'],round(q['ratio'],4))for q in out if q['tag']=='shCore'and q['code']=='gauss'and q['scale']=='broad'])
if __name__=='__main__':
    cameras();byangle();response()
    if '--part'not in sys.argv:posterior();short()
