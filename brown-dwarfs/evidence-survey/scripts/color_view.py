"""Verify line contrast reductions. Each fit reuses the same spectra."""
from robust_summary import *
from statistics import mean,stdev
from scipy.stats import chi2
BASE='spectral/profiles/colors/'
def save(name,data):summary('cd_color_'+name,data)
def data(mask):return stack(BASE+mask)
def f(r,k):return float(r[k])
def check(d,col,tol):
    assert max(abs(v)for v in floats(d,col))<tol,col
def unique(d,k,n):
    a=group(d,k)
    assert len(a)==len(d)==n,(k,len(a),len(d),n)
    return {k:v[0]for k,v in a.items()}
def basic():
    refs=data('check_*.csv');assert len(refs)==75
    for g in group(refs,'mode').values():
        assert len(g)==15 and sum(floats(g,'pixels'))==562376
    for k,tol in [('score_error',1.e-6),('covariance_error',1.e-8),('max_rv_step',.2)]:check(refs,k,tol)
    assert min(floats(refs,'min_signal'))>0.
    scans=data('tests.csv')
    runs=unique(scans,'k window clock',10*8+22+15*4)
    base=runs['0','full','one']
    check(scans,'identity',1.e-7)
    for r in scans:
        assert abs(f(r,'p')-chi2.sf(f(r,'gain'),int(r['dimension'])))<1.e-8
        assert abs(f(r,'temperature')/f(r,'temperature_sd')-f(r,'temperature_z'))<1.e-8
    records=data('changes/record_*.csv')
    assert len(records)==195
    for (name,),a in group(records,'test').items():
        assert len(a)==15 and sum(floats(a,'pixels'))==562376
        assert name!='base' or max(floats(a,'flux_rms'))==0.
    check(records,'max_dv',.00015);check(records,'covariance_error',1.e-7)
    changes=data('changes.csv')
    effects=[]
    for (tag,),a in group(changes,'perturb').items():
        x,y=sorted(a,key=lambda r:-f(r,'sign'))
        b=f(x,'input_value')
        assert b==-f(y,'input_value')>0.
        d=dict(perturb=tag,input=b)
        for col in [k[6:]for k in x if k.startswith('delta_')]:
            for u in (x,y):assert abs(f(u,'delta_'+col)-f(u,col)+f(base,col))<1.e-7
            d[col]=.5*(f(x,col)-f(y,col))
            d[col+'_center']=.5*(f(x,col)+f(y,col))-f(base,col)
        dest={'velocity':'common_free','thermal':'temperature','intensity':'intensity_free','odd':'odd_free'}.get(tag,tag)
        d['gain']=d[dest]/b
        assert .85<d['gain']<1.15
        effects.append(d)
    assert len(effects)==6
    for v in ['thermal','strength','wavelength']:
        m,=[r for r in effects if r['perturb']==v]
        assert abs(m['temperature'])<(110. if v=='thermal'else 2.)
    save('lines',refs);save('linear',scans);save('injections',effects)
    save('epochs',data('epochs.csv'));save('transfer',data('response.csv'))
    d=data('flex/motion.csv');assert len(d)==44
    check(d,'identity',1.e-6)
    e=unique(d,'fit structure sample',44)['base','common','full']
    assert abs(f(e,'temperature')-f(base,'temperature'))<1.e-8
    save('profiles',d);save('segments',data('flex/segments.csv'))
    return base
def refit():
    validate=data('refit/check_*.csv');assert len(validate)==15
    check(validate,'derivative',1.e-5);check(validate,'loss',1.e-6);check(validate,'identity',1.e-5)
    d=data('refit/motion_*.csv')
    Q=unique(d,'name stage window',240)
    assert len(group(d,'name'))==20
    check(d,'identity',1.e-6);check(d,'delta',.000025);check(d,'max_step',.000021)
    for r in group(data('refit/trace_*.csv'),'name').values():
        name=r[0]['name'];q=Q[name,'raw','full']
        assert len(r)==int(q['steps'])
        assert all(f(x,'objective')+1.e-6>=f(y,'objective')for x,y in zip(r,r[1:]))
        assert abs(f(r[-1],'delta')-f(q,'delta'))<1.e-8
    for k in ('common_free','even_free','odd_free','temperature','wavelength','strength'):
        assert abs(f(Q['fit','raw','full'],k)-f(Q['zero','raw','full'],k))<.2
    save('nonlinear',d);save('validation',validate)
    return Q
def period(raw,ref):
    a=data('times/controls_*.csv');b=data('times/peaks_*.csv');c=data('times/laws_*.csv')
    g=group(a,'name variable')
    assert len(g)==13 and len(a)==13*16*5
    unique(b,'name variable search',26);unique(c,'name variable kind',52)
    for (k,n),z in g.items():
        s,=[r for r in z if r['noise']=='measurement' and r['trend']=='constant']
        prev=raw if k=='base'else ref[k,'raw','full']
        assert abs(f(s,'signed')-f(prev,n+'_free'))<1.e-6
        assert abs(f(s,'sd')-f(prev,n+'_free_sd'))<1.e-6
    assert set(floats(b,'sims'))=={16384.}
    for k in ('p_independent','p_red','p_BERV','p_year','p_shuffle'):
        assert all(0.<x<=1. for x in floats(b,k))
    save('controls',a);save('period',b);save('noise',c)
def displaced():
    data1=data('flex/offsets/production/placebo*.csv')
    cell=unique(data1,'model h control',2*15*512)
    chips=sorted(set(int(r['h'])for r in data1))
    cuts={'all':chips,'omit2':[h for h in chips if h!=2],'order2':[0,1,2],'other':[h for h in chips if h>2],
          'long':[h for h in chips if h<9],'short':[h for h in chips if h>=9]}
    details=[];summary0=[];parts=[]
    for model in ['base','shape']:
        cells=group([r for r in data1 if r['model']==model],'h')
        for (k,),g in cells.items():
            z,=[r for r in g if not int(r['control'])]
            assert f(z,'shift')==0. and len(g)==512
            assert all(70.<=f(r,'shift')<=f(r,'span')-70. for r in g if r['control']!='0')
            parts.append(dict(z,larger=sum(abs(f(r,'z'))>abs(f(z,'z'))for r in g)))
        for tag,indices in cuts.items():
            rows=[]
            for i in range(512):
                block=[cell[model,str(h),str(i)]for h in indices]
                r=sum(floats(block,'score'));I=sum(floats(block,'info'))
                z=r/sqrt(I)
                w=sum(x*x for x in floats(block,'z'))-z*z
                rows.append(dict(model=model,part=tag,index=i,segments=len(indices),slope=1.e3*r/I,sd=1000./sqrt(I),
                     z=z,heterogeneity=w,df=len(indices)-1,information=I))
            r=rows[0].copy();x=floats(rows[1:],'z');n=sum(abs(a)>=abs(r['z'])for a in x)
            r.update(controls=len(x),as_extreme=n,share=n/len(x),plus_one=(n+1)/(len(x)+1),
                   control_mean=mean(x),control_sd=stdev(x),scatter_p=chi2.sf(r['heterogeneity'],r['df']))
            summary0.append(r);details.extend(rows)
            print(model,tag,round(r['slope'],1),round(r['sd'],1),n)
        g={r['part']:r for r in summary0 if r['model']==model}
        for v,w in [('order2','other'),('long','short')]:
            a,b,c=[g[k]for k in (v,w,'all')]
            assert abs(a['information']+b['information']-c['information'])<1.e-6
            a['vs_other']=(a['slope']-b['slope'])/sqrt(a['sd']**2+b['sd']**2)
    save('offset',summary0);save('offset_trials',details);save('offset_chips',parts)
if __name__=='__main__':
    main=basic();ref=refit();period(main,ref);displaced()

