"""Recompute velocity, parity and conditional-evidence tables for LP 312-49.

The sky branch has already used both absolute Gaia tracks. Never multiply
nominally independent likelihoods from the same Keck or Gaia pixels. Ratios
of pooled *integrals* are used, and the replicate extremes are numerical
diagnostics. None is a confidence interval on a physical property.
"""
from robust_summary import *
from statistics import mean
from collections import Counter
def lmean(a):
    assert a and all(map(isfinite,a))
    return lse(a)-log(len(a))
def aggregate(g,which='logint'):
    a=floats(g,which);assert len(a)==len(g)
    x=lmean(a);w=[exp(z-x)/len(g)for z in a]
    return dict(ln=x,lo=min(a),hi=max(a),n=len(g),
           ess=1./sum(z*z/float(r['ess'])for r,z in zip(g,w)),peak=max(z*float(r['peak'])for r,z in zip(g,w)),
           miness=min(floats(g,'ess')),maxpeak=max(floats(g,'peak')),half=max(floats(g,'half')))
def check(a):
    return int(a['hi']-a['lo']>.25 or a['peak']>.04 or a['miness']<100 or a['maxpeak']>.1 or a['half']>.4)
def byrun(a,k='rep'):
    g={int(t[k]):float(t['logint'])for t in a}
    assert len(g)==len(a)
    return g
def lines():
    raw='cold/nirspec/'
    for f,n in [('velocity/visits','velocities'),('velocity/test','simulation'),('velocity/series','calibration')]:
        g=read(raw+f+'.csv')
        if n=='simulation':assert len(g)==4 and sum(int(r['n'])for r in g)==1152
        if n=='calibration':assert len(g)==138
        summary('keck_'+n,g)
    cc=stack(raw+'differ/*empirical.csv')
    assert sum(1 for z in cc if z['subset']=='base'and z['sigma']=='3.4'and z['orders']=='full')==3
    summary('keck_direct',cc)
    def full(o,th):
        z=read(raw+'shifts/'+o+'_test_main.csv')
        g=read(raw+'shifts/'+o+'_compare_main.csv')if th else z
        assert len(z)==len(g)
        assert all((v['i'],v['j'])==(u['i'],u['j'])for v,u in zip(z,g))
        return z
    a=full('science',True)
    base={(r['i'],r['j']):r for r in read(raw+'shifts/base.csv')if int(r['j'])>=6}
    assert len(a)==len(base)==146
    for k in ('rv','err','quality','d0','d1','d2'):
        assert max(abs(float(r[k])-float(base[r['i'],r['j']][k])) for r in a)<.02
    p=stack(raw+'profiles/fit*.csv')
    assert len(list(D.glob(raw+'profiles/fit*.csv')))==142
    modes=[];transfer=[]
    for (key,op,cut),g in group(p,'target rule cut').items():
        z={(r['templates'],r['mode']):r for r in g}
        if ('prime','one') not in z:continue
        ref=z['prime','one']
        for (template,mode),d in z.items():
            assert d['pix']==ref['pix'] and d['nprof']==ref['nprof']
            w={k:d[k]for k in ('target','rule','cut','templates','mode','npar','trials','near','ok','bound','pix','chi')}
            for k in ('vN','vM','wN','wM','dv','uN','uM','du','sepN','sepM','fN','fM','dcent','Fmass0','vS','wS'):
                if d.get(k,''):w[k]=d[k]
            w['gain']=float(ref['chi'])-float(d['chi'])
            if d.get('held_free'):
                w['predict']=float(ref['held_free'])-float(d['held_free'])
                w['predict_fixed']=float(ref['held'])-float(d['held'])
            modes.append(w)
    focus=[w for w in modes if w['templates']=='prime' and w['cut']=='all' and w['mode']=='one']
    assert len([v for v in focus if v['target']=='w12B'])==10
    for (k,m,o),g in group([v for v in modes if v['cut'].startswith('remove')],'target templates mode').items():
        assert len(g)==3
        v={int(r['cut'][-1]):float(r['predict']) for r in g}
        transfer.append(dict(key=k,template=m,model=o,pred6=v[6],pred7=v[7],pred8=v[8],
            sum=sum(v.values()),npositive=sum(a>0. for a in v.values())))
    summary('keck_lines',focus);summary('keck_shape',modes);summary('keck_held',transfer)
def match():
    rows=[r for r in stack('cold/kmatch/transfer_*.csv')if int(r['n'])>2048]
    assert len(rows)==55*60
    assert max(floats(rows,'parity'))<1.e-10
    assert max(floats(rows,'qrA')+floats(rows,'qr'))<2.e-5
    assert max(floats(rows,'replay'))<1.e-6
    assert max(floats(rows,'pixel_diff'))<.001
    keys='c regime series n cut test'
    data=[];prior=[];out=[]
    for tag,a in sorted(group(rows,keys).items()):
        d=dict(zip(keys.split(),tag))
        m=group(a,'host');g=m['A',];h=m['B',]
        T=byrun(g,'r');S=byrun(h,'r');assert T.keys()==S.keys()
        u=aggregate(g);v=aggregate(h);z=v['ln']-u['ln']
        diff=[S[i]-T[i]for i in S]
        d.update(reps=len(g),lnBA=z,BA=exp(z),run_low=exp(min(diff)),run_high=exp(max(diff)),
                 essA=u['ess'],essB=v['ess'],maxA=u['peak'],maxB=v['peak'],flag=max(check(u),check(v)))
        for q,w,k in [(u,g,'A'),(v,h,'B')]:
            prior.append(dict(**{p:d[p]for p in keys.split()if p!='n'},draws=d['n'],host=k,**q,warning=check(q),support=mean(floats(w,'rate'))))
        data.append(d)
        if d['c']=='wise'and d['series']=='main'and d['n']=='65536':
            assert len(g)==8
            out.append(d)
    summary('keck_match',out);summary('keck_match_checks',data);summary('keck_match_support',prior)
    for k in ['planet','screen']:
        print(k,[(d['test'],round(d['BA'],2),d['flag'])for d in out if d['regime']=='planet'and d['cut']==k])
def rvs():
    d=read('cold/rvs/epochs.csv');assert len(d)==42
    assert all(r['valid_rv']=='false' for r in d)
    assert Counter(r['reason']for r in d)=={'512':31,'2048':11}
    e=stack('cold/rvs/effects/*kjMain*csv')
    assert len(e)==800 and max(floats(e,'grid')+floats(e,'normerr'))<.001
    table=[];ref={}
    for (op,j,k),a in group(e,'template branch test').items():
        g=[r for r in a if r['source']=='pixels']
        h=[r for r in a if r['source']=='off']
        assert len(g)==len(h)==8
        u,v=aggregate(g),aggregate(h)
        a0,a1=byrun(g),byrun(h)
        r=dict(template=op,branch=j,test=k,nEpoch=g[0]['nEpoch'],reps=len(g),ln_ratio=u['ln']-v['ln'],relative=exp(u['ln']-v['ln']),
               low=exp(min(floats(g,'add'))),high=exp(max(floats(g,'add'))),
               miness=u['miness'],ess=u['ess'],peak=u['peak'],flag=max(check(u),check(v)))
        if op=='gl752_main_clean':
            for t in a1:ref[j,k,t]=(a1[t],a0[t],next(q for q in g if int(q['rep'])==t))
        table.append(r)
    summary('keck_rvs',table);summary('keck_rvs_pixels',read('cold/rvs/summary.csv'))
    return ref
def conditional(px):
    fields='case scale recipe noise condition'
    sets={'kjMain':64,'kjOther':60,'kjMass':36,'kjTime':96,'kjDose':36}
    table=[];support=[];repeat=[];marg=[]
    for design,count in sets.items():
        d=stack('cold/conditional/'+design+'_*.csv')
        assert len(d)==48*count and max(floats(d,'err0')+floats(d,'qr')+floats(d,'rvcheck'))<2.e-5
        trials=[('K',d)]
        if design=='kjMain':
            used=[]
            for s in d:
                if s['condition']!='5' or s['test']not in ('sky','base','shift','tighter','looser'):continue
                r=s.copy()
                if r['branch']in ('star','both'):
                    off,on,t=px[r['branch'],r['test'],int(r['rep'])]
                    assert abs(float(s['logint'])-off)<1.e-6
                    for key in ('logint','ess','peak','half'):r[key]=t[key]
                used.append(r)
            trials.append(('K_RVS',used))
        for data,v in trials:
            for tag,g in sorted(group(v,fields).items()):
                p=dict(design=design,data=data,**dict(zip(fields.split(),tag)))
                grid=group(g,'branch test');level={};est={}
                for (b,j),a in grid.items():
                    t=aggregate(a)
                    support.append(dict(**p,branch=b,test=j,**t,warning=check(t),support=mean(floats(a,'rate'))))
                    level[b,j]=t;est[b,j]=byrun(a)
                    if design=='kjMain'and data=='K'and tag[-1]=='5'and j in ('sky','base','shift','tighter','looser','lines'):
                        q=join(dict(**p,branch=b,test=j),a,' '.join(y+z for y in ('Bmass','BP','Be','Balpha','BK','Amass','AP','Ae','Aalpha','AK','deltaA','deltaB','deltaLong','mbb','longP','longE')for z in ('05','16','50','84','95')))
                        marg.append(q)
                for b,j in sorted(grid):
                    z='zero';a='star';base0='base' if j in ('shape','shift')else j
                    y=level[b,j];m=level[b,'sky']
                    E=lambda branch,test:level[branch,test]['ln']
                    ratio=lambda branch,test:E(branch,test)-E(branch,'sky')
                    score=ratio(b,j);ref=ratio(z,base0)
                    shifted=ratio(z,'shift') if j in ('base','shift','shape')else None
                    keys=[(b,j),(b,'sky'),(z,base0),(a,base0),(z,'sky'),(a,'sky')]
                    warn=max(map(lambda k:check(level[k]),keys))
                    s=dict(**p,branch=b,test=j,lnsky=m['ln'],ln_spec=score,
                        sky_vs_null=exp(m['ln']-E(z,'sky')),predict_vs_null=exp(score-ref),
                        predict_vs_A=exp(score-ratio(a,base0)),joint_vs_null=exp(y['ln']-E(z,base0)),
                        joint_vs_A=exp(y['ln']-E(a,base0)),ess=y['ess'],peak=y['peak'],miness=y['miness'],
                        flag=warn,replicates=y['n'],mass_warning=int(b=='pair'and float(p['scale'])<70.))
                    if shifted is not None:s['predict_vs_offset']=exp(score-shifted)
                    if (b,j)==('both','base'):
                        for label,br in [('star','star'),('planet','planet')]:
                            s['joint_vs_'+label]=exp(y['ln']-E(br,j))
                    ind=set.intersection(*(set(est[key])for key in keys));assert len(ind)==y['n']
                    runs=[];u=[]
                    for i in sorted(ind):
                        x=lambda c,t:est[c,t][i]-est[c,'sky'][i]
                        t0=x(b,j)-x(z,base0);t1=x(b,j)-x(a,base0)
                        runs.append(t0);u.append(t1)
                        if p['condition']=='5'and design=='kjMain':
                            repeat.append(dict(**p,branch=b,test=j,rep=i,ln_vs_0=t0,ln_vs_A=t1))
                    s.update(lo=exp(min(runs)),hi=exp(max(runs)),low_A=exp(min(u)),high_A=exp(max(u)))
                    table.append(s)
    summary('keck_support',support);summary('keck_integrals',table);summary('keck_repeats',repeat);summary('keck_orbit_runs',marg)
    focus=[r for r in table if r['design']=='kjMain' and r['condition']=='5']
    summary('keck_joint',focus)
    for v in focus:
        if v['test']=='base' and v['data']=='K_RVS':
            print(v['branch'],*[round(v[k],4)for k in ['predict_vs_A','predict_vs_null','predict_vs_offset','flag']])
def longcheck():
    p=stack('cold/physical/keck/compare_*.csv');d=stack('cold/physical/keck/tail_*.csv')
    for r in p:
        assert float(r['d50'])<=float(r['d95'])<=float(r['d99'])
    assert len(p)==70 and len(d)==2520
    summary('keck_long_only',p);summary('keck_long_tails',[r for r in d if r['shift']=='5.5'])
if __name__=='__main__':
    lines();match();conditional(rvs());longcheck()
