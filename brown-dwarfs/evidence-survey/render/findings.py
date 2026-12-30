"""New observations and checks, using the same row definitions as the plots."""
from insights import *
from current import grid
def pct(x,n=1):return f'{x*100:.{n}f}%'
def hd_summary():
    t=matched()
    h=one('overview',id='206893')
    n=load('hd206893_fields')
    assert len(n)==22 and len([r for r in n if r['body']=='B'])==13
    raw=one('gaia_replay',key='206893')
    sky=hold_data()[0]
    rows=[[r['name']+(' †' if r['caution'] else ''),odds(r['A0']),odds(r['B0']),odds(r['geometric_BA'])]+[digits(r[k],3) for k in ('gaia','hip','rv','image_c','lnBA')]for r in t]
    a=grid(['Selection','A/0','B/0','B/A','Gaia A','Hipparcos A','RV A','c−A','ln(B/A)'],rows)
    checks=grid(['Selection','A/0','B/0','B/A forward','B/A reverse'],[[r['name']]+[odds(r[k])for k in ('aug_A','aug_B','aug_BA','aug_revBA')] for r in t])
    return f"""## 3. HD 206893 and the host ambiguity

**With separate physical priors, the known system suffices.** A/0 is {odds(f(h,'A0'))}, B/0 is {odds(f(h,'B0'))} and AB/A is {odds(f(h,'AB_A'))}. These [reference fits](results/sky_velocity.csv) allow c to orbit the star. They include {raw['baseline']} Gaia positions and {raw['gaia_rvs']} Gaia radial velocities of A, other stellar velocities, Hipparcos scans, relative imaging, and the companion spectroscopy available for this test. We used the likelihood across each of [22 reconstructed GRAVITY fields](results/hd206893_fields.csv), 13 on B and nine on c. Several measurements of c have competing positions. Fitting the entire field lets those alternatives enter once each, replacing the previous point locations.

### Is the same angular wobble equally plausible on either body?

Take any trial orbit in B−A and put exactly the same trace on the opposite host. Reverse its sign and scale its mass using the two different subsystem masses. The residual on B−A is then the same at fixed wide-orbit parameters. A’s absolute positions retain the displacement only under the A hypothesis. Its velocities probe the line-of-sight motion. They can be insensitive to a nearly face-on orbit. Relative observations of c also respond to A. This is why the two hosts need not fit equally well.

{a}

In this [transfer test](results/matched_attribution.csv), the last five columns use natural logarithms. We average the four channels’ contributions over every order of adding them to the relative-motion fit. The signed shares sum to the total before rounding. B/A is the geometric average across runs. The separately summarized A/0 and B/0 need not divide to exactly this value. The transfer uses the same orbital range for the two hosts. Its purpose differs from the physical search in the preceding paragraph.

- **Shared range.** Require the orbit to fit the adopted size limits on both sides. The two largest contributions are {t[0]['rv']:.3f} log units from stellar velocities and {t[0]['gaia']:.3f} from Gaia. The stellar data can separate the origins even though the B model barely improves on 0.
- **470–540 days.** Relax the size cuts to test the previously discussed signal. Here Gaia provides more of the separation. The interval was selected after examining the data.
- **277.59 days.** Fix the period and require an appreciable amplitude, equivalent to 1.2–2.6% of the B-subsystem mass. The dagger flags sensitivity to the numerical integration. A large B/A here mainly rejects the imposed alternative on A.

A [separate integration](results/assign_temper.csv) includes the B spectra, inserts the extra orbit into the base solution and compares the estimate from the reverse direction. The forward and reverse estimates are cross-checks of the same ratios.

{checks}

### What changes when a period or reduction is selected?

An early 500-day concentration was sensitive to the July 2023 GRAVITY observation at MJD 60127. In that fit, removing the observation reduced the probability in the window from about 53% to about 2%. In the reconstructed survey the 0.6–1 Jupiter mass, 60–130 day [cell](results/mass_period.csv) gives B/0 of 1.77 under one calibration and 0.76–0.86 under three alternatives. The wider search shows no comparable preference. These cases share science exposures and should be compared separately.

### Predict Gaia positions from the other observations

Withhold the stellar Gaia sky data from the orbit fit. Remove the six fitted frame directions from the data and each predicted track. Under the known system the RMS drops from {sky['obs']*1000:.0f} to {sky['after']*1000:.0f} µas. In an independent-noise simulation with the fitted orbital uncertainties, **{pct(sky['p_peak'])}** of blind searches reached at least the observed maximum. At specified periods 277.59 and 500 d the tail fractions are {sky['p277']:.3f} and {sky['p500']:.3f}. A small measured peak is compatible with the predicted stellar motion. A satellite acting only on B would not be directly visible in this series.

{held_text()}

[Transit predictions](results/held_gaia_curves.csv) · [Prediction scores](results/held_gaia.csv) · [Noise-scale check](results/held_scale.csv) · [Gaia transfer simulations](results/held_transfer.csv) · [Compression in the orbit fits](results/compressed.csv)
"""
def held_text():
    entries=hold_data()
    t=grid(['Star','Visits','Before (µas)','After (µas)','Total scatter p','Peak p','Peak fraction p'],
        [[q['system'],q['n'],digits(1000*q['obs'],0),digits(1000*q['after'],0)]+[digits(q[k],3)for k in ('p_chi','p_peak','frac_tail')]for q in entries])
    rows=[]
    for amp,period,shared in [(50,500,30),(100,500,30),(100,500,80),(100,277.59,30),(100,365.25,30),(200,500,30)]:
        a=one('held_transfer',hd='206893',period_days=float(period),amp=float(amp),J=shared/1000.)
        rows.append([period,amp,shared]+[' / '.join(pct(f(a,l+k))for l in ('','series_'))for k in ('classify','det','recover')])
    tests=grid(['Period (d)','Scale (µas)','Shared noise (µas)','Known orbit','Blind detection','Period recovered'],rows)
    return f"""We repeated the prediction on twelve other stars. These are simulation upper-tail fractions under the adopted noise model, each with a frequency search where appropriate. HR 7672 has more total scatter than expected, but the largest peak as a fraction of the total is unexceptional. Several stars show unusually low scatter. The peak fraction helps check whether a conservative noise scale has hidden a prominent periodic component. PZ Tel has 64 visits in this stricter control and 69 in the reference survey.

{t}

### Why a summary of Gaia can miss the information

Inject a stellar displacement into the withheld visits at the real scan angles and dates. Compare the individual transits with three successive, overlapping catalogue-like fits to those same measurements. Keep their covariance. Each cell gives **individual visits / three summaries**. These are simulated summary products constructed for the comparison.

{tests}

With a known waveform, choose which host produced it, giving each equal prior probability. For blind detection, search 10–1,000 days and require a peak exceeding the 99th percentile of simulated null maxima. Recovery additionally requires a period within 10% of the true one. At 500 days, 100 µas and 30 µas shared noise the three-summary detection rate varies from 24% to 45% across fits. [Across all thirteen stars](results/held_transfer_periods.csv), median period recovery at that setting rises from 2.9% with summaries to 58.0% with epochs. The injection changes the stellar sky data alone. A real stellar planet would also affect the other channels. The percentages measure the information in the withheld data under the stated conditions."""
def clock_text():
    obs=templates()
    def cell(t):return f"{t['K_one']:.0f} ± {t['sd_one']:.0f}"
    meas=grid(['Spectrum','Same 21 nights','All available','Omit four lows'],
         [[d[0]['name']]+[cell(x)for x in d]for d in zip(*(q['entries'] for q in obs))])
    v=obs[1]['entries'][2];s=fast()
    return f"""### Can a line correction erase a real orbit?

Use the exact [published waveform](https://github.com/kevinmhoy/Nature_Hoy-2026/blob/fd648c9d06069b0d3f45415f27a15a39435c8e8c/Keplerian_Fitting/datalogs/CD352722/Updated_Open_K2_Priors/k1/tables/param_minimal.dat) at 171.112 d. Protect this waveform by projecting it out before learning the line correction. Then estimate its signed amplitude. Values are in m/s, with one standard deviation. The published series has 23 dates and the other reductions have 22. The first column holds the observing nights fixed. The four low measurements were identified retrospectively.

{meas}

For the empirical shape fit on 22 nights, conditional measurement noise accounts for {v['sd_noise_one']:.0f} m/s and uncertainty in the correction and noise parameters for {v['sd_shape_one']:.0f} m/s in quadrature. The published phase was selected from these data. This test measures how much of that pattern different reductions retain.

We also inserted opposite signed shifts into **562,376 actual spectral pixels**, relearned the templates and repeated the extraction. A true 318 m/s displacement produced a 308 m/s change under the coupled model with a 250 m/s amplitude prior. A zero-centroid asymmetric distortion with a 650 m/s shape coefficient produced 258 m/s of apparent displacement. Its measured asymmetry has the opposite sign from the real one when the velocities have the same sign. This particular distortion alone cannot explain both observations. A different response to activity or a real orbital contribution remains possible.

A [rotation check](results/cd_spin.csv) integrates all phases at 2–15.6 hours and at 10–300 days, including the finite integrations. The slow signal wins by {s[0]['margin']:.2f} log units for the published velocities and {s[1]['margin']:.2f} for the rigid reduction. But the odd line change also prefers slow variability by {s[3]['margin']:.2f} log units. Rejecting a coherent rapid sinusoid does not establish an orbital origin.

[Protected amplitudes](results/cd_clock_protected.csv) · [Proper amplitude priors](results/cd_clock.csv) · [Pixel injections](results/cd_clock_response.csv) · [Sign check](results/cd_clock_phase_response.csv)"""
def pairs_text():
    s=pairs()
    g=grid(['Pair','Nominal B mass (Jupiter)','10–30 d','30–100 d','100–300 d','100–300 d with planet'],
            [[t['name'],digits(t['m_host_Mj'],1)]+[pct(t[k]) for k in ('period_10','period_30','period_100','planet_period_100')]for t in s[:6]])
    h0=one('contrast_summary',case='hd107692-hip-ground-smallA-aged')
    h1=one('contrast_summary',case='hd107692-hip-ground-smallA-aged-flagW-gBroad')
    count=sum(r['interval_cannot'] for r in s)
    return f"""### What can the 25 paired-track targets actually exclude?

The 14 pairs of the first extension and [11 additional pairs](results/extended_survey.csv) let us test each host separately. The three [blended controls](results/overview_blended.csv) had two or fewer usable B visits under the default cut. They do not enter the 55-system count. Some of the other secondaries have uncertain masses or membership.

For {int(count)} of 25 pairs, the [strongest circular peak on B](results/pair_peak_test.csv) is too large for a dark satellite to explain fully, at the adopted masses, fractional mass at most 0.10, eccentricity at most 0.8 and a frequency within half an inverse baseline of the peak. G 239−25 is the exception. Its peak has a Gaussian noise tail fraction of 0.57. A smaller satellite could remain hidden in any system. The minimum Gaussian probability for a peak on B after the frequency search is 0.0116 for L 347−72, before allowing for the number of targets.

The six pairs below have the highest 100–300 day period recovery at the 10% mass scale. Compare with a **2.2% median** over all 25. The first three period columns require the strongest peak to be on B, above the threshold and within 10% of the true period. The last column allows a second motion on A and applies the calibrated B-only test.

{g}

**G 210−26 B** provides a mass-specific check. For a total mass of 75 Jupiter masses and a 4–5 Jupiter mass satellite at 100–300 days, AB/A is 0.024. Alternative scan and acceleration models give 0.013–0.057. The mass conversion depends on age. A strong 0.303-day TESS signal [comes from a nearby eclipsing binary](results/g210_tess_location.csv). It cannot date the host.

**HD 107692** illustrates the danger of a single abnormal image. For a companion scale of 80 Jupiter masses the 4–5 Jupiter mass, 100–300 day factor B/0 changes from {f(h0,'focus_B0'):.2f} to {f(h1,'focus_B0'):.2f} on allowing a position bias at large measured image gradients and extra dispersion on incomplete scans. This is a calibration sensitivity. A unique pixel correction is not established.

**G 239−25** has two Keck reductions of overlapping exposures. With the additional SOPHIE velocities A/0 is 2.38 or 1.11 depending on which Keck velocities are used. The [satellite factors](results/marginal_moon.csv) are 0.89 and 0.89 without a stellar planet and 0.89 and 0.87 with one. Its inferred mass favors a stellar secondary.

**2M1707−0558** illustrates a known stellar signal. Including the primary’s catalogue ephemeris [changes the residual A/0](results/paired_odds.csv) from about 1,273 to 1.32. AB/A is 0.94. **HD 89744** includes both established b and the long-period c model in the reference comparison. A further short-period stellar object is strongly constrained by velocities. The reference B test remains close to one.

[Source identities](extended/targets.csv) · [Absolute-track simulations](results/extended_recovery.csv) · [CCD image checks](results/window_screen.csv) · [Image-model sensitivity](results/contrast_summary.csv) · [G 210−26 intervals](results/g210_regions.csv)"""
def indi_text():
    ref=one('overview',id='indi')
    q=grid(['Measurements','Satellite around Ba','Satellite around Bb'],
           [[name]+[digits(f(one('indi_mass_comparison',key=k,side=m),'bf'),4)for m in ['Ba','Bb']]
            for k,name in [('gaia','Gaia alone'),('naco','Gaia and NACO'),('jovian','All data'),('early','All, 10–40 d'),('sub','All, 0.3–1 Jupiter mass')]])
    return f"""### ε Indi Ba and Bb

Here A and B denote the two brown dwarfs. We fit their two absolute tracks and 101 relative coordinates. The distant star constrains distance separately. The wide search gives {odds(f(ref,'A0'))} for an extra orbit on Ba and {odds(f(ref,'B0'))} on Bb. A restricted test reveals which measurements actually constrain a satellite. The first three rows test **1–1.8 Jupiter masses at 60–130 days**, with interactions included. The last two change one range at a time.

{q}

The last full-data comparison in the nominal range disfavors those satellites by factors of about 35 on Ba and 85 on Bb. Most of the additional constraint comes from the NACO imaging. The Ba result weakens when we vary CCD weights. The period and mass interval was examined during the search. These conditional comparisons should not be read as a universal mass limit.

[Physical ranges](results/indi_mass_comparison.csv) · [Imaging contributions](results/indi_image_gain.csv) · [Dynamical checks](results/indi_survival.csv)"""
def gl_text():
    p=[one('gl_refit_common',noise=k,kind='all',group='all') for k in ('shared0','shared300','half300')]
    return f"""The mass difference between the wide and tight orbits motivates two distinct tests. Does the wide orbit require extra dynamical mass? Is there independent periodic motion of the Ba–Bb barycentre? Changes in interferometric scale or a shift of the relative orbit can also affect the inferred mass.

Compare a model with an interacting third body to one that allows a mass discrepancy without orbital motion of the pair. The [joint re-evaluation](results/gl_refit_common.csv) gives factors of {f(p[0],'BF_motion'):.2f} if the common nightly velocity error is zero, {f(p[1],'BF_motion'):.2f} at 300 m/s, and {f(p[2],'BF_motion'):.2f} after integrating a half-normal error prior with that scale. These comparisons have numerical warnings. The sign of the preference changes under credible error models. A mass discrepancy alone does not establish an orbit. A possible 122-day planet on the star requires its own annual-window check."""


def chroma():
    sets=colors_data();v=sets[0]
    g=grid(['Pixel fit','22 nights','Omit four lows'],
          [[a['name']]+[f"{u['temperature']:.1f} ± {u['temperature_sd']:.1f}"for u in (a,b)]for a,b in zip(*[q['rows']for q in sets])])
    c=one('cd_color_injections',perturb='velocity')
    t=one('cd_color_injections',perturb='thermal')
    return f"""### Do all the lines of B move together?

An orbit should shift the lines together. The [new test](results/cd_color_lines.csv) gives each wavelength a score based on how strongly the line changes its velocity information between 1,700 and 1,900 K in model spectra. It measures differences after giving every night its own common velocity, line depth and shape. A negative number means a **smaller** signed velocity amplitude in lines whose sensitivity increases at higher temperature. These are m/s per standard deviation of the score, at the published 171.112-day phase.

{g}

The apparent difference survives tightening the atmospheric transmission cut from 90% to 97%. It weakens when omitting the reddest order, omitting the four lows, or allowing larger observer and detector residuals. An [injected common velocity](results/cd_color_injections.csv) of 318 m/s gave only {f(c,'temperature'):.2f} m/s in this diagnostic. A 100 m/s differential shift gave {f(t,'temperature'):.1f} m/s.

The effect has limited specificity. With every detector allowed its own other changes, **{v['exceed']} of {v['trials']}** deliberately [misaligned labels](results/cd_color_offset.csv) give a larger standardized difference. The blind 10–800 day [search](results/cd_color_period.csv) of the initial linear measurement peaks at {v['peak']:.2f} d, with a tail fraction of {v['tail']:.2f} under independent noise. This is a warning about wavelength dependence. It neither independently confirms a 171-day clock nor establishes a particular atmospheric mechanism.

[All nonlinear refits](results/cd_color_nonlinear.csv) · [Shape freedom](results/cd_color_profiles.csv) · [By detector](results/cd_color_segments.csv) · [Annual controls](results/cd_color_controls.csv)"""
def stellar_spectra():
    v={r['id']:r for r in load('overview')}
    a,b=v['4747'],v['72946']
    assert a['source']==b['source']=='results/spectrum_alias_joint.csv'
    return f"""Reintegrating the narrow stellar velocity periods together with the companion spectra gives B/0 and AB/A of **{f(a,'B0'):.3f} and {f(a,'AB_A'):.3f}** for HD 4747 and **{f(b,'B0'):.3f} and {f(b,'AB_A'):.3f}** for HD 72946. For HD 4747 the companion spectra lower AB/A by 6%. For HD 72946 the change is under 1%. The systemic velocity and noise of A enter the spectral prediction at each orbit. [Joint likelihoods](results/spectrum_alias_joint.csv) · [Period intervals](results/spectrum_alias_modes.csv) · [Integration checks](results/spectrum_alias_checks.csv)"""
