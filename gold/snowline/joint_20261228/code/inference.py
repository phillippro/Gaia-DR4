"""Common-amplitude fit, held-out tests and population-model sensitivity."""
from likelihood import *
import sys
from collections import Counter

MAIN=[('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('delay','planet'),
      ('inward','planet'),('early','planet'),('late','planet'),('dispersion','planet'),('viscous','planet'),
      ('fixed','heavy'),('small_grains','heavy'),('fixed','light'),('fixed','jupiter'),('small_grains','jupiter'),
      ('fixed','common'),('fixed','lowhost'),('fixed','highhost'),('radius','planet')]
def main_models(blocks=1,draws=256):
    return [Likelihood(gdata(draws=draws)),Likelihood(rdata(blocks=blocks,draws=draws))]

def baseline():
    start=time.monotonic()
    terms=main_models()
    all_terms=[*(Joint(t) for t in terms),Joint(*terms)]
    rows=[];bg=[];priors=[];term_info=[];coeff=[];cal=[]
    for t in terms:
        print(t.data.info(),t.data.flags.get('excluded',[]),flush=True)
        term_info.append(t.data.info())
        obs=t.data.event;sel=t.data.selection
        for smooth in ['power','simple','broad','period','flex']:
            t0=t if smooth==t.smooth else Likelihood(t.data,smooth)
            null=t0.template('fixed').fit()
            estimates,diag=t0.report(null)
            bg.append(dict(survey=t.data.name,background=smooth,score=null.score,loglike=null.loglike,
               evaluations=null.evaluations,gradient=null.error,min_info=diag['min_eigen'],dark=diag['selection'].sum(),
               observed_twin=sum(diag['bg']),expected_twin=t.data.const.sum(),parameters=len(t0.columns)))
            for k,x in enumerate(estimates):
                coeff.append(dict(survey=t.data.name,background=smooth,**x,prior_sd=1./np.sqrt(t0.invvar[k])))
            if t0 is t:
                for i,s in enumerate(t.data.keys):
                    priors.append(dict(survey=t.data.name,object=s,background_probability=diag['bg'][i]))
    save(R/'fit_inputs.csv',term_info);save(R/'backgrounds.csv',bg)
    save(R/'coefficients.csv',coeff);save(R/'object_mixture.csv',priors)
    for feature,band in MAIN:
        for t in terms:t.template(feature,band)
        compatible=all_terms
        if band=='jupiter':compatible=[all_terms[1]]
        for j,group in enumerate(compatible):
            estimate_interval=(group.label=='Gaia+RV' and band in ('heavy','planet','common') and
                    feature in ('fixed','small_grains','grown_grains','delay','inward')) or (
                    feature in ('fixed','small_grains') and band in ('planet','jupiter'))
            row=group.report(interval=estimate_interval)
            rows.append(row)
            if group.label=='Gaia+RV' and band=='planet':
                for t in terms:
                    f=t.fit(row['A']);diag=t.calc(f.b,row['A'],True)
                    cal.append(dict(feature=feature,sample=t.data.name,A=row['A'],
                      gain=f.score-t.fit().score,attributable_selected=sum(diag['selection']*row['A']*
                      t.delta[t.ne:]/(1+row['A']*t.delta[t.ne:])),dark_total=diag['selection'].sum()))
        print(feature,band,round(rows[-1]['A'],4),round(rows[-1]['delta'],4),round(rows[-1]['doubling'],4),
              'elapsed',round(time.monotonic()-start,1),flush=True)
        save(R/'amplitudes.csv',rows)
    save(R/'excess_counts.csv',cal)

def profiles():
    terms=main_models()
    rows=[]
    points=[0,.1,.2,.3,.4,.5,.7,1.,1.25,1.5,1.75,2.,2.5,3.,4.,5.,6.,8.,10.,14.,20.]
    for feature,band in [('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('delay','planet'),('fixed','heavy')]:
        group=Joint(*terms).template(feature,band)
        for a in points:
            rec=dict(feature=feature,band=band,A=a,combined=group.delta(a),derivative=group.slope(a))
            for t in terms:
                point=t.fit(a);rec[t.data.name]=point.score-t.fit(0).score
                rec['grad_'+t.data.name]=point.error
            rows.append(rec)
        save(R/'profiles.csv',rows)
        print(feature,band,flush=True)

def sensitivities(name):
    start=time.monotonic()
    field=name=='Gaia'
    combos=[('default',{}),('uniform_e',dict(ecc_power=0.)),('e_power_1',dict(ecc_power=1.)),
            ('more_draws',dict(draws=256,blocks=1)),('different_draws',dict(replicate=3)),
            ('broad',dict(smooth='broad')),('flex',dict(smooth='flex')),('no_interactions',dict(smooth='simple')),
            ('wider_priors',dict(smooth='wide')),('stronger_priors',dict(smooth='strict')),('period_wide',dict(smooth='broad_period'))]
    if field:
        combos+=[('no_twins',dict(twin=0.)),('five_per_mille',dict(twin=.005)),('intact',dict(noise='intact')),
              ('white',dict(noise='synthetic')),('restore_12',dict(include_shared=True)),('mass_error',dict(perturb=.05)),
              ('cleaner',dict(exclude_flags=True)),('first_posterior',dict(which=0)),('second_posterior',dict(which=1))]
        combos+=[('without_block_'+str(k),dict(jack=k)) for k in range(3)]
    else:
        combos+=[('no_metallicity',dict(fe=False)),('rv_only',dict(mass_draw='isotropic')),('catalogue',dict(mass_draw='reference')),
               ('less_weight',dict(mass_draw='soft')),('no_hip',dict(mass_draw='gaia_only')),('all_fits',dict(mass_draw='unfiltered')),
               ('without_mass_error',dict(exact_m=True)),('all_hosts',dict(full_host=True))]
        combos+=[('members_'+k,dict(membership=k)) for k in ('edges','clean','stable','strict','extended','snapshot')]
        combos+=[('screen_'+k,dict(response=k)) for k in ('ideal','any_rv','rv_20','rv_05','joint_05')]
        combos+=[('matched_'+k,dict(membership='rv'+k,response='rv_'+k)) for k in ('05','20')]
        combos+=[('without_'+k,dict(drop=k)) for k in ('HARPS','AAT','CLS')]
        combos+=[('only_'+k,dict(survey=k)) for k in ('HARPS','AAT','CLS')]
        combos+=[('leave_mass_disputes',dict(omit={'HD217786','HD224538','HD202206','HD66428'}))]
    rows=[]
    for tag,kw in combos:
        smooth=kw.pop('smooth','period')
        fe=kw.pop('fe',True)
        cloud=gdata(**kw) if field else rdata(**kw)
        model=Likelihood(cloud,smooth,fe)
        # Fixed doubling and the signed score are recorded for every scenario, even at a boundary.
        for feat in ['fixed','small_grains','grown_grains']:
            pop=Joint(model).template(feat)
            row=pop.report()
            rows.append(dict(case=tag,**row,**cloud.info()))
        print(tag,round(rows[-3]['A'],3),round(rows[-3]['doubling'],3),round(rows[-2]['doubling'],3),round(time.monotonic()-start,1),flush=True)
        save(R/('sensitivity_'+name+'.csv'),rows)
if __name__=='__main__':
    for task in sys.argv[1:] or ['baseline']:
        if task in ('Gaia','RV'):sensitivities(task)
        else:dict(baseline=baseline,profiles=profiles)[task]()
