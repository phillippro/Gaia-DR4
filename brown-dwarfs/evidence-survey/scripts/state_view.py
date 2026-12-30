"""Assemble orbital summaries and predictions from independent draws.

Keep medians of replicate quantiles, the variation across scrambles,
and the prior sensitivity separate. Local normalizations have no
meaning as global binary versus single-star evidence.
"""
from pair_views import *
from collections import Counter
DSET=dict(stateMain=(16,8),stateCal=(48,4),stateMass=(24,6),stateNoise=(32,4),
          absState=(16,8),absCal=(48,4),absMass=(24,6),absNoise=(32,4),
          depthPilot=(4,2),depCommon=(4,2),depA=(8,8),depB=(8,8),
          depAOpt=(16,4),depBOpt=(24,4),depASplit=(28,4),depBSplit=(32,4),
          depAQuiet=(8,4),depBQuiet=(8,4),hDepth=(4,2),hOrbitTest=(4,2),hOrbAn=(8,4),
          rMass=(16,8),rOrder=(8,4),rPoint=(16,4),rSensitivity=(24,4),rProfiles=(40,4))
if '--cal'in sys.argv:DSET.update(rCal=(48,4),rHold=(12,4))
def aggregate(full,inputs=DSET,prefix='state'):
    tables=[];sky=[]
    for tag,(num,reps)in inputs.items():
        d=rows(tag,'elements')
        s=[r for r in d if r['prior']=='state']
        if not full and len(s)<num:continue
        assert len(s)==num,(tag,len(s),num)
        n=Counter(r['code']for r in d)
        assert all(int(v['nvisit'])>0 and int(v['valid'])>0 for v in d)
        for key,thr in [('timing',1.e-7),('integrate',2.e-6),('jacobian',2.e-5),('verify',2.e-6)]:bound(d,key,thr)
        # Quadrature test includes proposals far out in the tails.
        for k,g in labels(d,'key tag code form prior'):
            f=dict(**k,**repeated(g,reps),nvisit=g[0]['nvisit'],noise=g[0]['noise'],parallax=g[0]['phi'],
                    mlo=g[0]['mlo'],mhi=g[0]['mhi'],meanlog=avg(g,'ln'),log_sd=rms(g,'ln'))
            join(f,g,'ess valid min_eigen',[min],['min'])
            join(f,g,'peak half verify integrate jacobian quad timing jhigh',[max],['max'])
            qmid(f,g,'P ecc alpha au peri frac mt m1 m2 sep PA E N pmE pmN accE accN area depth radial projected speed plx muE muN jitter color maxRel wide wideRatio')
            join(f,g,'outer_tail ecc_tail mass_tail m1_sub m2_sub m2_small bound_ok',[median],['mid'])
            f['sparse']=int(f['ess_min']<100. or f['peak_max']>.05 or f['log_sd']>.12 or f['half_max']>.45)
            f['quadrature_flag']=int(f['quad_max']>.001)
            f['pilot']=int(tag in ('depthPilot','depCommon','hDepth','hOrbitTest','hOrbAn'))
            f['fmin']=.04 if k['key']in ('a23','a30')else .15
            f['fmax']=.50 if 'ordered'in k['form']else .85
            f['reject']=int(tag=='depthPilot' and k['code']=='a1')
            tables.append(f)
        pred=rows(tag,'projected');assert len(pred)==num*15
        for k,g in labels(pred,'key tag code form year'):
            assert len(g)==reps
            t=dict(**k,reps=len(g));qmid(t,g,'E N sep PA')
            join(t,g,'p40 p60 p100 p150 p250',[median],['mid'])
            sky.append(t)
    summary(prefix+'_orbits',tables);summary(prefix+'_sky',sky)
    if prefix!='state':return
    u=rows('directTrial','search')
    assert len(u)==12 and all(float(r['status'])>0 and float(r['bad'])==0 for r in u)
    alt=rows('dirQuiet','search')
    if full or alt:
        assert len(alt)==6 and all(float(r['status'])>0 and float(r['bad'])==0 for r in alt)
        u+=alt
    bound(u,'verify',5.e-5)
    summary('state_direct',u)
    print('uncertain or sparse',sum(r['sparse'] for r in tables),'quadrature',sum(r['quadrature_flag']for r in tables))
def combined(tag='link33',prefix='linked'):
    v=rows(tag,'link');assert len(v)==8*7*4
    for k in ('posterior_check','verify'):bound(v,k,1.e-5)
    out=[]
    for k,g in labels(v,'rho sys'):
        assert len(g)==8 and len({r['rep']for r in g})==8
        z={**k,'reps':len(g),'samples':sum(floats(g,'N')),'n':g[0]['paired'],'lag':g[0]['dt_max']}
        contrast(z,g,'ell','base','correlation')
        if float(k['rho'])==0.:assert abs(z['ln_correlation'])<1.e-8
        qmid(z,g,'pi diff ma mb a1 a2 b1 b2 dist dE dN speed escape ratio jA jB')
        join(z,g,'peak posterior_check verify',[max],['max'])
        join(z,g,'ess ess_A ess_B',[min],['min'])
        join(z,g,'p_b1_80 p_b2_80 p_b1_13 p_b2_13 below_esc',[median,stdev],['mid','sd'])
        out.append(z)
    summary(prefix+'_pair',out)
if __name__=='__main__':
    aggregate('--full'in sys.argv)
    if '--link'in sys.argv:combined()
