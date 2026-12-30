"""Results added after the original 28-system survey. Refresh from tables."""
from evidence import *
def grid(headers,rows):
    def line(c):return '| '+' | '.join(map(str,c))+' |'
    return '\n'.join([line(headers),line(['---']+['---:']*(len(headers)-1))]+[line(r) for r in rows])
def profile_entries():
    names=[('fixed','Neither'),('even','Symmetric changes only'),('skew','Asymmetric changes only'),
           ('joint','Both'),('weak','Both, narrower slope prior'),('lax','Both, wider slope prior'),
           ('narrow','Both, 3.5 km/s kernel'),('scale2','Both, 2 km/s kernel'),
           ('nl0R','Rigid, reoptimized'),('nl5V','Neither, reoptimized'),('nl5X','Both, reoptimized')]
    refs={r['case']:r for r in load('cd_doppler')}
    return [dict(label=text,case=tag,**numbers(refs[tag],
               'B0 ABA mixed lo hi Kb50 ms50 ms95 slopeOdd50_0 peak170')) for tag,text in names if tag in refs]
def paired_entries():
    a={r['case']:r for r in load('paired_odds')}
    rows=[]
    for q in load('paired/targets.csv'):
        r=a[q['key']]
        assert int(r['caution_B'])==0
        rows.append(dict(name=q['name'],key=q['key'],A=int(r['n_A']),B=int(r['n_B']),
                    **numbers(r,'images nrv BF_A0 BF_B0 BF_AB_A flag_A0')))
    assert len(rows)==14
    return rows
def dyn_examples():
    labels={'single':'One eccentric orbit','pro-CC':'Two circular, same direction',
            'retro-CC':'Two circular, opposite directions','retro-EC':'Eccentric outer, opposite directions',
            'retro-EE':'Both eccentric, opposite directions'}
    rows=[]
    for r in load('spectral/profiles/mutual/fits/compared.csv'):
        v=numbers(r,'chi nvar P K e Kin ein')
        rows.append(dict(key=r['key'],label=labels[r['key']],Pin=f(r,'Pin') if v['Kin'] else None,**v))
    return rows
def why_profiles():
    trials=profile_entries()
    tab=grid(['Velocity response allowed','B/0','AB/A','B with A marginalized','Range over repeats'],
        [[r['label'],*[odds(r[k]) for k in ['B0','ABA','mixed']],odds(r['lo'])+'–'+odds(r['hi'])] for r in trials])
    s=one('cd_doppler',case='joint')
    k=one('cd_doppler_coupling',case='joint',law='mix')
    n=one('cd_nonlinear',name='nl5')
    watch=[]
    for case,label in [('optAj','First nod'),('optBj','Second nod'),('shortX','Short wavelengths, separate predictor'),
                       ('longX','Long wavelengths, separate predictor'),('orderoddX','Odd orders, separate predictor'),
                       ('orderevenX','Even orders, separate predictor'),('extX','External synthetic spectrum')]:
        a=get('cd_doppler',case=case)
        if a:
            t=a[0];watch.append([label,odds(f(t,'B0')),odds(f(t,'ABA')),odds(f(t,'mixed'))])
    extra=('\n\n'+grid(['Additional check with both slopes','B/0','AB/A','B with A marginalized'],watch)) if watch else ''
    return f'''### The largest uncertainty is what moved the lines

Moving an entire absorption line changes its apparent velocity. Changing one wing of the line can also move the estimated velocity. A planet around A has no direct way to do either to B. The distinction matters for interpreting the 169-day signal.

For the **22 dates with public spectra**, we measured a translation, a symmetric distortion and an asymmetric distortion together. We allowed every date its own translation before looking for any period. The asymmetric changes peak at **165.5 days**, close to the **168.4-day** peak of the rigid shifts. A smooth correlated-noise model produces an equally high peak somewhere in the search in 15% of simulations. The period match on its own is inconclusive.

The table shows how the satellite odds change when the apparent translation can also track measured distortions. “Neither” still measures and adjusts both distortions in the pixels. It fixes both additional velocity responses at zero. The rigid fit in the previous table used only translations and included two more dates.

{tab}

The fitted response to the asymmetric component is **{f(s,'slopeOdd50_0'):.2f} [{f(s,'slopeOdd16_0'):.2f}, {f(s,'slopeOdd84_0'):.2f}]** in the reference basis without a satellite. The same distortion model without a satellite has log evidence {f(k,'ln_coupled0_over_fixed1'):.1f} above an uncoupled satellite fit. Across the two slope priors and the different kernel widths, allowing asymmetry changes the conclusion. Within the coupled model alone, the 95th percentile of satellite mass *if present* is {f(s,'ms95'):.2f} Jupiter masses. The shape family was developed on these spectra, so this number is model-dependent.

**What supports the line-shape interpretation?** The two telescope nods give a correlation of 0.945 in the odd distortions. When a complete season is withheld from template learning, a rigid shift measured in one wavelength half correlates with asymmetry in the other at −0.82 and −0.91, depending on direction. Reoptimizing the full model on {int(n['pixels']):,} pixels reproduces the asymmetric variation with correlation {f(n,'odd_vs_linear'):.3f}. A separate injection test recovers 97.5–102.7% of imposed shifts when the response is fixed. This checks local sensitivity to a real translation.

**What remains uncertain?** The independent 1800 K synthetic template gives much weaker evidence for asymmetric changes. The pixel tests share the observing conditions and some calibration information. Their agreement cannot tell us whether the cause is B’s atmosphere, instrumental response or the way the spectrum is inferred. A smaller orbital signal might coexist with any of these.{extra}

[Velocity and shape series](results/cd_doppler_nights.csv) · [Model comparisons](results/cd_doppler.csv) · [Full pixel refits](results/cd_nonlinear.csv) · [Separate nods](results/cd_nod_differences.csv) · [Separate wavelengths](results/cd_profile_splits.csv) · [Injections](results/cd_doppler_injections.csv) · [Period tests](results/cd_doppler_period.csv)

### Does a second spectrograph resolve the ambiguity?

A [Keck/KPIC observation](https://arxiv.org/pdf/2511.19588#page=13) of the velocity of B relative to A supplies an independent date. With the quoted 100 m/s error and no additional offset the 24-night factor rises from 75.7 to 86.3. The 22-night coupled result moves from 0.0396 to 0.0406. Uncertain zero points weaken this comparison. The [offset tests](results/cd_kpic.csv) use that datum once.'''

def dynamic_note():
    fits=dyn_examples()
    table=grid(['Velocity fit','Outer days','Inner days','Parameters','χ²'],[
        [x['label'],digits(x['P'],2),digits(x['Pin'],2),int(x['nvar']),digits(x['chi'],2)] for x in fits])
    return f'''### Do two proposed satellites survive each other’s gravity?

The [preprint](https://arxiv.org/pdf/2607.05193#page=7) gives a 169.45- and 87.46-day pair. The authors’ [updated two-orbit solution](https://github.com/kevinmhoy/Nature_Hoy-2026/blob/fd648c9d06069b0d3f45415f27a15a39435c8e8c/Keplerian_Fitting/datalogs/CD352722/Updated_88_day_K2/k2/tables/param_minimal.dat) gives 171.45 and 87.35 days. We first reproduced all 23 velocity residuals of the updated solution. We then let both proposed satellites perturb each other. A limit based on the host star's tide alone does not test those interactions.

For a 31-Jupiter-mass subsystem seen edge-on, initializing the archived solution at the first observation changes the predicted velocities by **271 m/s RMS** if the satellites move in the same direction and **25 m/s** if their orbital angular momenta point in opposite directions. In a separate circular phase grid at the preprint periods and amplitudes, 6 of 256 same-direction starts and all 256 opposite-direction starts met our finite 1,000-year retention criterion. Those counts describe the particular grid.

We therefore refitted the published velocities with the interactions included. Each row is an example found by local optimization, with the same observation errors, fitted zero point and fixed jitter. The two-orbit examples kept both semimajor axes within 20% at the ends of integrations 1,000 years forward and backward. The velocity data overlap the spectroscopy above. These χ² comparisons are separate from the joint Bayes factors.

{table}

A single eccentric orbit fits these velocities at least as well as either circular pair shown. The surviving same-direction example shifts to about 70 days for the inner orbit. Opposite directions can retain a period near 87 days. The eccentric examples improve the residuals with more parameters. Neither the orbital directions nor a second satellite are established. These finite integrations neglect the host star's tide and cannot show survival over the system's age.

[Phase tests](results/cd_mutual.csv) · [Archived solutions](results/cd_archived_dynamics.csv) · [Nodal angles](results/cd_archived_angle_bins.csv) · [Interacting fits](results/cd_refit_dynamics.csv) · [Forward and backward checks](results/cd_refit_checks.csv)'''

def new_data_note():
    return '''### A test on six reserved observing dates

The [six additional CRIRES+ dates](spectral/future_spectra.csv) run from 8 March to 5 November 2026. Their scheduled public releases are in March–November 2027. We used their times for prediction. We rehearsed a six-date reduction on older spectra, preserving the independent velocity zero point, the even and odd profile measurements and their full covariance.

At a nominal 1% false-positive threshold, the [simulated test](spectral/profiles/predictive_linear.csv) distinguishes an uncoupled satellite from the coupled no-satellite model about 99% of the time for steady or representative historical shapes. It falls to 34% if profile changes closely imitate the orbital prediction. When *both* models allow a velocity response to line shape, power for the remaining satellite is only 4–5%. The practical goal for those dates is to test what explains the large velocity excursions. A small moon would remain hard to detect.

[Independent reducer](spectral/reduce_reserved.py) · [Predictive score](spectral/score_profiles.py) · [Three-run calibration](spectral/linear_forecast.py)'''

def added_pairs():
    z=paired_entries()
    rows=[[r['name'],f"{r['A']} / {r['B']}",int(r['images']),int(r['nrv']),odds(r['BF_B0']),odds(r['BF_AB_A'])] for r in z]
    grid1=grid(['Target','A / B transits','Images','Stellar velocities','B/0','AB/A'],rows)
    add=''
    if (R/'hd89744.csv').exists():
        w=get('hd89744',case='hd89744-ground-hip',model='AB')
        if w:
            v=w[0]
            add=f"\n\nFor **HD 89744**, a [separate physical fit](results/hd89744.csv) includes the known 257-day planet on A throughout. It adds Hipparcos and {int(v['ground'])} ground-based velocities to both Gaia tracks and the primary's RVS series. The satellite factor is {odds(f(v,'B0'))} without the long-period stellar candidate and {odds(f(v,'AB_A'))} with it. The stellar-planet comparison has a different prior range from the short-orbit screen above."
    return f'''### Fourteen further systems with separate absolute tracks

Each row uses its own reference fit and a 10–300 day search for motion on B. Several of these objects could be low-mass stars or unresolved multiples. Counts refer to the inputs in the row. More observations enter the dedicated tests below.

{grid1}

Adding a stellar orbit leaves the satellite comparisons close to one. For example, **2M1707−0558** has strong motion on A in the basic fit. Including its known astrometric ephemeris [changes the remaining A/0](results/paired_odds.csv) from about 1,273 to 1.32. The satellite factor after allowing an extra stellar orbit is 0.94 in that control. This is an example of why a short-period signal alone cannot locate a new body.{add}

**G 210-26 B** gives a more useful constraint at large mass. For 100–300 days and 4–5 Jupiter masses, AB/A is 0.024 at a total B-side mass of 75 Jupiter masses. Alternative scan and acceleration models give 0.013–0.057. This disfavors that restricted population, with less sensitivity to smaller objects. In simulations with an unrelated stellar planet and a total B-side mass of 50 Jupiter masses, the blind search recovers the correct period for only 4.4% of 1.5-Jupiter-mass injections and 91.8% at 5 Jupiter masses. Its 90% recovery threshold moves from 4.82 to 6.31 Jupiter masses if the subsystem mass rises from 50 to 75.

Age limits the mass conversion. Gaia reports a 32.4-day rotation period for A in three of 21 segments. Independent photometric checks are ambiguous. Six TESS sectors show a strong 0.303-day variation, but [difference images in three sectors](results/g210_tess_location.csv) place it within 0.17 pixel of a neighbouring eclipsing binary and roughly 1.8 pixels from A. We excluded that variation as an age indicator.

[All paired comparisons](results/paired_odds.csv) · [Recovery](results/paired_power.csv) · [G 210-26 intervals](results/g210_regions.csv) · [Mass dependence](results/g210_completeness.csv) · [Age sensitivity](results/g210_scales.csv)'''

