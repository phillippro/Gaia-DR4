"""Check the paired optical and infrared likelihood and the order of A1/A2.

Use comparison fits on the same posterior bank to test old positions.
The dedicated mass-ordered integrals avoid estimating a small ordering
probability by counting a handful of samples of the unrestricted fit.
"""
from plate_signal_view import *
from math import log10
def ext(tags,k):
    return [r for tag,c in tags for r in rows0(k,c,tag)]
def summary0(g,ks):
    r=dict(reps=len(g))
    cols=[q for q in ks if all(x.get(q)for x in g)]
    r.update(medians(g,cols,['tail','chi','ess','delta','norm','additional','joint_ess']))
    return r
def summarized(g,ks):
    a=summary0(g,ks.split())
    for k in ('mass','frac','m1','m2','absolute','pi','expected','res','sig','fK','dk','period','muE','muN','ecc','jitter','mB','fracB','pB'):
        fields=[k+p for p in ('05','16','50','84','95')]
        if not all(v.get(fields[2])for v in g):continue
        a.update(medians(g,fields,[fields[2]]))
        assert np.min(np.diff([a[v]for v in fields]))>=0.
    a['limited']=int(len(g)!=8 or a.get('ess_lo',0.)<100. or max(val(g,'peak'))>.05)
    return a
def mass():
    d=ext([('irCheck',56),('irOrdered',40)],'mass')
    assert len(d)==96*7
    check(d,'input_test',2.e-5)
    unique(d,'key form rep choice')
    out=[]
    for lab,t in grouped(d,'key form choice'):
        assert len(t)==8
        g=[x for x in t if int(x['used'])]
        r=dict(**lab,k=t[0]['k'],ek=t[0]['ek'],light=t[0]['light'],N=sum(val(t,'N')),used=sum(val(t,'used')),reps=len(g),limited=1)
        if g:
            for x in g:
                assert float(x['ess'])>=.999999 and n(x,'peak')<=1.00000001
                if lab['choice']in ('total','stars','broad','tight'):
                    assert abs(n(x,'supports')-1.)<1.e-6
                if 'ordered'in lab['form']:assert n(x,'ordered')>.999999
            r.update(summarized(g,'domain calorder porder ess peak same supports ordered substellar agrees delta norm'))
        out.append(r)
    output('dual_mass_light',out)
def position(tags):
    d=ext(tags,'predict');curves=ext(tags,'orbit')
    colors=ext(tags,'colors')
    exp=ext([x for x in tags if x[0]!='nightCut'],'exposure')
    unique(d,'tag key form mode rep')
    unique(curves,'tag key form mode rep')
    unique(colors,'tag key form mode side band rep')
    unique(exp,'tag key form mode im rep')
    for k,l in [('input_test',2.e-5),('frame',1.e-5),('check',2.e-5)]:check(d,k,l)
    st=by(curves,'tag key form rep mode')
    for r in d:
        assert n(r,'samples')==n(r,'testN')==8192 and n(r,'expected')==n(r,'nA')*2
        assert n(r,'minval')>0. and 0.<=n(r,'maxcorr')<1.
        assert n(r,'joint_ess')>500. and n(r,'joint_peak')<.03 and n(r,'TV')<1.
        assert abs(n(r,'joint')-n(r,'old')-n(r,'additional'))<1.e-5
        for k in ('tail','nighttail'):
            assert abs(n(r,k)*8193.-round(n(r,k)*8193.))<1.e-6
        for t,k in [('Gaia','base'),(r['mode'],'joint')]:
            q,=st[tuple(r[x]for x in ('tag','key','form','rep'))+(t,)]
            for i,j in [('norm',''),('ess','_ess'),('peak','_peak')]:
                assert abs(n(q,i)-n(r,k+j))<1.e-6
    comp=[];pos=[];light=[];ind=[]
    for lab,g in grouped(d,'tag key form mode'):
        assert len(g)==8
        z=summary0(g,'nA nB nights mixed minval maxcorr light scale chi expected replicate tail gauss maxnight nighttail maxstd meanE meanN light_prior leak base_ess old_ess joint_ess joint_peak additional TV halves'.split())
        z.update(full_prediction=logsumexp(val(g,'joint'))-logsumexp(val(g,'old')),max_test=max(val(g,'check')))
        comp.append(dict(**lab,**z))
    for lab,g in grouped(curves,'tag key form mode'):
        r=summarized(g,'light norm ess peak domain ordered both')
        if lab['form'].endswith('ordered'):assert r['ordered']>.999999
        pos.append(dict(**lab,**r))
    for lab,g in grouped(colors,'tag key form mode side band'):
        assert len(g)==8 and max(val(g,'below')+val(g,'above'))<.5
        light.append(dict(**lab,**summary0(g,['f','below','above'])))
    for lab,g in grouped(exp,'tag key form mode im'):
        assert len(g)==8 and len({a['mjd'] for a in g})==len({a['band']for a in g})==1
        for axis in 'EN':
            assert max(abs(val(g,'obs'+axis)-val(g,axis)-val(g,'delta'+axis)))<1.e-6
            assert min(val(g,'sig'+axis)-val(g,'sky'+axis))>0.
        ind.append(dict(**lab,band=g[0]['band'],**summary0(g,'mjd nref t obsE obsN E N deltaE deltaN skyE skyN sigE sigN cov s0 s1'.split())))
    for name,x in [('prediction',comp),('orbit',pos),('light',light),('exposures',ind)]:output('dual_'+name,x)
    return st
def order(g):
    d=[r for tag in ['rBright','rMass','rPS']for f in sorted((S/'cold/windows'/tag).glob('elements_h30_*csv'))for r in rd(f)]
    assert len(d)==160
    unique(d,'form prior rep')
    check(d,'jacobian',2.e-5);check(d,'verify',2.e-5)
    st=by(d,'form prior')
    out=[]
    for (f,p),d0 in st.items():
        if 'ordered'in f:continue
        d1=st[f+'ordered',p]
        assert len(d0)==len(d1)==8
        for mode in ['images']+(['Gaia','paired','long','long_K']if p=='state'else []):
            def value(q):
                if mode=='images':return n(q,'ln')
                which=q['form']
                a='dualOrdered'if 'ordered'in which else (
                    'dualBase'if mode in ('Gaia','paired')else ('longSky' if which=='common' else 'longModel'))
                b,=g[a,'w30',which,q['rep'],mode]
                return n(q,'ln')+n(b,'norm')
            if mode.startswith('long') and ('longModel','w30',f,'0','long')not in g and f!='common':continue
            z,y=[np.asarray([value(q) for q in sorted(v,key=lambda a:int(a['rep']))])for v in (d0,d1)]
            prior=(.50-.04)/(.85-.04)
            diff=y-z
            # Both terms use their own normalized uniform density in mass fraction.
            r=prior*np.exp(logsumexp(y)-logsumexp(z))
            out.append(dict(form=f,prior=p,mode=mode,p0=prior,p=r,lBF=np.log(r/prior),lo=prior*np.exp(min(diff)),hi=prior*np.exp(max(diff)),
                se_log=np.std(diff,ddof=1)/np.sqrt(len(diff)),ess0=min(val(d0,'ess')),ess1=min(val(d1,'ess')),ratio_G=10.**(-.4*1.12)))
    output('dual_order',out)
if __name__=='__main__':
    tags=[('dualBase',56),('dualOrdered',40),('longSky',24),('nightCut',8)]
    if '--part'not in sys.argv:tags.append(('longModel',32))
    mass();order(position(tags))
