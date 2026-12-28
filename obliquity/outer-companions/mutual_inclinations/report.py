"""Produce data-linked numerical tables for the research note."""
from common import *
import sys
DRAFT='--draft' in sys.argv
PRE='intermediate' if DRAFT else 'astro'
def f(x,n=2):return f'{float(x):.{n}f}'.replace('-','−')
def signed(x,n=2):return f'{float(x):+.{n}f}'.replace('-','−')
def pct(x):return f'{100.*float(x):.1f}%'
def interval(lo,hi,n=2):return f'[{f(lo,n)}, {f(hi,n)}]'
def dbox(r):return f"{signed(r['q50'])} {interval(r['q025'],r['q975'])}"
def star(s):return s.replace('pi Men','π Men').replace('HD 39091','π Men')
def format_err(r,base,lo,hi):
    return f"{float(r[base]):g} (−{float(r[lo]):g}, +{float(r[hi]):g})".replace('(-','(−').replace('−-','−')
out=[]
def para(x=''):out.append(x+'\n')
def table(h,rr):
    rows=list(rr)
    assert rows and all(len(r)==len(h)for r in rows)
    out.append('| '+' | '.join(h)+' |')
    out.append('| '+' | '.join(['---']+['---']*(len(h)-1))+' |')
    for r in rows:out.append('| '+' | '.join(str(v) for v in r)+' |')
    out.append('')
def joint():
    para('# Inclination and obliquity results')
    para('[Overview](README.md) · [Methods](METHODS.md) · [Source record](provenance.json) · [Validation log](logs/verify.log)')
    para('All entries count systems once within a sample. Different samples share observations and targets. The first two sections describe measured quantities. The final section makes additional assumptions about the missing angles.')
    para('## Published orbits')
    para('Signed projected stellar obliquity λ, minimum tilt Δ, and inclinations are in degrees. Parentheses give the quoted lower and upper errors. The last column is the median necessary cone opening for the restricted precession model with its central 68% range. It is a prediction conditional on the history. The final three systems exceed the adopted mass cut.')
    a=sorted(build_joint(),key=lambda r:(1-r['planetary'],r['abs_lambda']));req=by(R/'precession.csv')
    rows=[]
    for r in a:
        h=r['host'];t=req[h]
        rows.append([star(r['inner']),r['outer'][-1],f(r['outer_mass_mj']),format_err(r,'lambda_deg','lambda_lo','lambda_hi').replace('-','−'),
            f(r['in_i']),format_err(r,'out_i','out_lo','out_hi'),format_err(r,'tilt_min','tilt_lo','tilt_hi'),
            f(t['required50'],1)+' '+interval(t['required16'],t['required84'],1)])
    table(['Inner planet','Outer','Mass (Mⱼ)','λ','Inner i','Outer i','Δ','Required cone'],rows)
    para('[Pairs, mass errors and references](results/joint_pairs.csv) · [Precession thresholds](results/precession.csv) · [Competing spin measurements](../results/angle_measurements.csv) · [Alternative nodes](results/node_examples.csv)')
    para('### Tests of projected obliquity against minimum tilt')
    rank=by(R/'rank_tests.csv','case')
    per={r['case']:r for r in read(R/'perturbations.csv') if r['method']=='published_minimum'}
    items=[]
    for case,label in [('planets','Outer mass median <13 Mⱼ'),('all_mass','All joint fits'),('original_giant_hosts','Original giant hosts'),('giant_planet_pairs','Giant hosts below mass cut'),
        ('mass_upper_below_13','84th mass percentile <13 Mⱼ'),('prior_quality_planets','Same quality cuts as epoch screen'),
        ('planets_alternate_lambda','Alternative spin estimates'),('no_catalogued_stellar_pair','No catalogued stellar companion')]:
        r=rank[case]
        items.append([label,r['n'],signed(r['rho'],3),f(r['p_two_sided'],3),signed(r['tau_b'],3),dbox(per[case])if case in per else '—'])
    table(['Subset','N','Spearman ρ','Nominal p','Kendall τ','Median ρ and 95% of measurement draws'],items)
    para('The nominal two-sided p-values assume exchangeable ranks. Removing one planet pair at a time gives ρ between −0.262 and +0.214. For the nine pairs, varying the assumed mass–tilt covariance and selecting below 13 Mⱼ on each draw gives median ρ between +0.05 and +0.17. Every 95% range spans zero.')
    para('Changing several spin estimates at once gives a nominal p of 0.043 for all 12, and 0.613 in the nine below the mass cut. The 18 RV-constrained archive systems give ρ = +0.396 and a Monte Carlo p of 0.103. These are exploratory alternatives. The [three true stellar angles in the joint catalogue](results/true_spin_angles.csv) versus Δ give ρ = +0.50 and exact p = 1.00.')
    para('[Rank tests](results/rank_tests.csv) · [One host omitted](results/leave_one_out.csv) · [Measurement draws](results/perturbations.csv) · [Mass cuts](results/mass_membership.csv) · [Additional fits](results/secondary_tests.csv) · [Figure-based checks](results/extension_exact.csv) · [All rank placements](results/extension_orders.csv)')
    para('### Precision and observing strategy')
    para('In 20,000 conditional no-trend replications at the actual nine hosts, the simulated mean ρ is −0.29 with a central range from −0.82 to +0.40. The simulation uses their current angle precision and a common plane dispersion with median 18.6°. The empirical right-tail fraction at the observed ρ is 0.176. A toy model that doubles the tilt scale from 12° to 24° above 30° projected obliquity has mean true-plane ρ near +0.41. The approximate median lower bounds yield a mean ρ near −0.15 at these same errors. The direction of the effect can be obscured.')
    power=[r for r in read(R/'design_simulation.csv') if int(r['n']) in [9,16,50,100,150,200]]
    para('In a separate planning experiment the errors are equal across hosts. Each entry is the simulated frequency of exceeding the two-sided 5% rank threshold. A third of the stars have larger projected obliquity. The two groups have the stated Fisher scales. These scenarios omit catalogue selection.')
    table(['Systems','12° vs 12°','12° vs 24°','12° vs 36°'],[[n]+[pct(v['rejection_fraction']) for v in power if int(v['n'])==n]for n in [9,16,50,100,150,200]])
    para('[Host-specific replications](results/observed_design.csv) · [Approximation checks](results/observed_precision.csv) · [Generic design](results/design_simulation.csv) · [Missing stellar angles](results/missing_angles.csv) · [Hypothetical measurements](results/followup_scenarios.csv)')
def astro():
    para('## Astrometry without outer RVs')
    ga=by(R/(PRE+'_draw_correlations.csv'),'variant');r=ga['reference'];q=by(R/(PRE+'_mass_checks.csv'),'subset')
    para(f"Across 16 nonannual motion signals, the median correlation of |λ| with Δ is **{dbox(r)}**. Selecting below 13 Mⱼ on each draw gives **{dbox(q['draw_mass_below13'])}** for a median of {float(q['draw_mass_below13']['median_N']):g} systems. The brackets show 95% of draws for these hosts. They omit population sampling uncertainty and the possibility that the motion has another cause.")
    data=sorted(read(R/(PRE+'_orbits.csv')),key=lambda r:abs(float(r['lambda_deg'])))
    def row(t):
        d=lambda k:f(t[k+'50'],1)+' '+interval(t[k+'16'],t[k+'84'],1)
        return [t['inner'],f(abs(float(t['lambda_deg'])),1),d('tilt'),d('P'),d('mass'),pct(t['frac_mass_below13']),'Yes' if t['beyond_acc']=='1' else '—']
    para('The orbit summaries show the median and middle 68% under the one-companion model. P is in years, mass in Jupiter masses and angles in degrees. The probability column is conditional on this model. The last column indicates a signal beyond a smooth acceleration in the earlier search.')
    table(['Inner planet','Abs. λ','Δ','P','Mass','Below 13','Curvature test'],[row(r) for r in data])
    para('[Final orbit summaries](results/astro_orbits.csv) · [Shared hosts](results/astro_overlap.csv) · [Earlier best orbits](results/gaia_only_profiles.csv) · [Profile sensitivity](results/arc_tests.csv) · [Fit repeatability](results/astro_checks.csv)')
    variants=[]
    for key,label in [('reference','Reference'),('shared25','25% noise variance shared within visits grouped by time'),('period25','Period ≤25 yr'),('low_e','Eccentricity ≤0.6'),('massed','Extra mass weight proportional to M⁻¹ᐟ²')]:
        variants.append([label,16,dbox(ga[key])])
    for key,label in [('draw_mass_below13','Mass below 13 per draw'),('above_acc','Beyond simple acceleration'),('no_stellar_multiples','Single-star catalogue hosts'),('giant_inners','Inner mass ≥0.3 Mⱼ'),('no_overlap','Exclude shared joint-fit hosts')]:
        variants.append([label,f(q[key]['median_N'],0),dbox(q[key])])
    table(['Scenario','N or median N','Median ρ and central 95% of draws'],variants)
    para('Detection simulations on the 16 time series give mean flag probabilities of 28.9% for edge-on outer orbits and 34.6% for face-on outer orbits under the stated broad prior. This difference motivates a selection sensitivity test in the model below.')
    para('[Mass subsets](results/astro_mass_checks.csv) · [Priors and noise](results/astro_draw_correlations.csv) · [One host omitted](results/astro_leave_one_out.csv) · [Orientation injections](results/orientation_summary.csv)')
    rows=[]
    for tag,n in [('quick',1024),('intermediate',2048),(PRE,4096)]:
        c=read(R/(tag+'_draw_correlations.csv'))
        checks=read(R/(tag+'_checks.csv'))
        rows.append([n,signed(c[-2]['q50']),signed(c[-1]['q50']),dbox(c[0]),f(max(col(checks,'range_median_i')),1)+'°',pct(max(col(checks,'range_frac_low_mass')))])
    table(['Particles per run','Run A ρ','Run B ρ','Pooled ρ','Largest median i shift','Largest change in mass probability'],rows)
    para('The two runs at each resolution use independent seeds. Their differences reflect numerical repeatability. Large mass-probability changes indicate individual orbits whose mass classification is unstable.')
    para('### Published stellar obliquities in the motion sample')
    a=by(R/(PRE+'_psi_checks.csv'),'model');u=a['reference']
    para(f"Six hosts have published ψ estimates. Comparing ψ with the Gaia-only median lower bound gives ρ = {signed(u['central_rho'],3)} and nominal exact p = {f(u['p_exact'],3)}. Propagating uncertainties gives {dbox(u)}. Orbit validation and the unknown inner node still matter.")
    table(['Inner planet','ψ (°)','Δ (°)','Stellar reference'],[[r['inner'],format_err(r,'psi','psi_lo','psi_hi'),f(r['tilt50'],1)+' '+interval(r['tilt16'],r['tilt84'],1),r['ref']] for r in read(R/(PRE+'_psi_pairs.csv'))])
    para('[Angle sources](results/astro_psi_sources.csv) · [Six estimates](results/astro_psi_pairs.csv) · [Alternative ψ and exclusions](results/astro_psi_checks.csv)')
def model():
    para('## Modelled three-dimensional angles')
    para('The first model lets the dispersion of true orbital plane tilts change with projected obliquity. The second integrates over stellar inclination as well, using a spin prior from 233 other stars. A positive slope β means broader plane tilts at higher obliquity. The Bayes factor compares a variable dispersion with a constant dispersion. The two fits overlap and must not be multiplied.')
    rows=[]
    for name,variants in [('population',[('planets','Nine published planet pairs'),('all_mass','Twelve published companions'),('giant_planet_pairs','Seven giant planet pairs'),('omit_HAT-P-11','Omit HAT-P-11')]),
                           (PRE+'_population',[('reference','Gaia only'),('selection_scenario','Gaia with detection adjustment')])]:
        d=by(R/(name+'.csv'),'model')
        for tag,title in variants:
            r=d[tag]
            rows.append([title,r['n'],pct(r['Pr_broader']),f(r['BF_slope_over_null']),signed(r['median_difference'],1)+'° '+interval(r['diff_lo95'],r['diff_hi95'],1)])
    para('### Plane tilt φ against projected obliquity')
    para('The angle difference compares the conditional population median plane tilt at |λ| = 90° with that at 0°. The brackets give 95% credible intervals under the free-slope model.')
    table(['Data','N','Pr(β > 0)','Bayes factor','Difference in median φ (°)'],rows)
    para('### Plane tilt φ against true stellar obliquity ψ')
    for src,title,items in [('spin_joint','Published orbits',[('working','Planet pairs'),('replace_two_psi','Use two reported ψ values'),('replace_three_psi','Include disputed ψ for HD 118203'),('all_mass','All companion masses'),('no_benchmarks','Giant planet pairs'),('omit_HAT-P-11','Omit HAT-P-11'),('omit_pi_Men','Omit π Men'),('wide_core','Broader aligned spin component'),('isotropic','Isotropic spins'),('slope_sd_0.5','Narrower slope prior'),('slope_sd_1.5','Broader slope prior')]),
         ('intermediate_spin_gaia' if DRAFT else 'spin_gaia','Gaia-only orbits',[('working','All motion signals'),('replace_six_psi','Use six reported ψ values'),('six_psi_only','Only those six hosts'),('selection_scenario','Detection adjustment'),('omit_overlap','Omit shared published hosts'),('no_stellar_multiples','Single-star catalogue hosts'),('giant_inners','Inner mass ≥0.3 Mⱼ'),('isotropic','Isotropic spins')])]:
        table2=by(R/(src+'.csv'),'variant');vals=[]
        for key,label in items:
            t=table2[key]
            vals.append([label,t['n'],pct(t['Pr_broader']),f(t['BF_slope_over_null']),signed(t['population_rho50'])+' '+interval(t['population_rho025'],t['population_rho975'])])
        table([title,'N','Pr(β > 0)','Bayes factor','Population ρ and 95% interval'],vals)
    para('These intervals describe the chosen distribution of acute plane angles and directed stellar obliquities, conditional on the model with a free slope. The assumed spin prior, unobserved nodes and tiny sample all limit interpretation. The prior for population ρ already spans roughly −0.65 to +0.65 at 95%. The result for all companion masses is especially sensitive to the three heavy objects and is not a planet-only inference.')
    para('[Spin calibration](results/spin_calibration.json) · [Published projected-angle model](results/population.csv) · [Gaia projected-angle model](results/astro_population.csv) · [Published 3D model](results/spin_joint.csv) · [Gaia 3D model](results/spin_gaia.csv)')
if __name__=='__main__':
    joint();astro();model()
    path=Path('RESULTS.md')
    path.write_text('\n'.join(out),encoding='utf-8')
    print('Wrote',path,'with',len(out),'entries')
