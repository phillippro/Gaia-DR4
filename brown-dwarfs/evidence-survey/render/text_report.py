"""Readable results with links into checked CSV tables. No sampler dependencies."""
from evidence import *
from current import why_profiles, dynamic_note, new_data_note
from findings import counts,matched,hd_summary,clock_text,indi_text,pairs_text,gl_text,chroma,stellar_spectra
import re,sys
from extension import DAY,base_info
from observations import report as observing_report
from extension_text import surface_text,new_work

def row(*x):return '| '+' | '.join(map(str,x))+' |'
def table(h,rows):
    return '\n'.join([row(*h),row(*['---' if i==0 else '---:' for i in range(len(h))])]+[row(*r) for r in rows])
def link(k,title=None):return f'[{title or k}](results/{k}.csv)'
def number(x,n=1):return f'{x:.{n}f}'
def pct(x,n=1):return number(x*100,n)+'%'
def ref(s,u):return f'[{s}]({u})'
def caption(r,k,n=1):
    return ('{0} [{1}, {2}]').format(*[digits(r[k+a],n) for a in ('50','16','84')])
def main():
    items=coverage()
    a,b,c=cd()
    d=matched()
    size=counts()
    h0=next(m for m in items if m['id']=='206893')
    f0,fc,f1=forecasts()[:3]
    assert fc['sd']==.1 and f1['sd']==.03
    cx=one('copied_wobble',hd='206893',branch='470_540')
    t=get('twin_odds',case='extended') or get('twin_odds',case='robust')
    tr=t[0]
    note='with the additional 2018, 2019 and 2022 HST visits' if tr['case']=='extended' else 'with HST visits through 2016'
    date=DAY
    nref,peak,peak2=base_info()
    o=[f"""# Which body is moving?

**A joint search for companions to brown dwarfs** · {date}

[Interactive results](REPORT.html) · [Printable report](REPORT.pdf) · [Methods](METHODS.md) · [Inputs and references](SOURCES.md) · [Reproduce the analysis](REPRODUCTION.md)

## Findings

**No new exomoon is secure in this analysis.** A roughly 170-day variation is measured in CD−35 2722 B. A planet around A cannot directly produce that variation in the spectrum of B. On the **same 22 nights**, the satellite Bayes factor changes from **{f(one('cd_doppler',case='vel'),'mixed'):.1f}** with rigid shifts to **{f(one('cd_doppler',case='joint'),'mixed'):.3f}** with changes in width and asymmetry coupled to velocity. An external spectral template gives **{f(one('cd_doppler',case='extX'),'mixed'):.2f}**. The outcome depends strongly on the spectral model. The exposures overlap [the discovery data](https://doi.org/10.1038/s41586-026-10751-w). The satellite interpretation needs an independent test.

**HD 206893 shows why absolute astrometry matters.** We recovered the missing Gaia series for the star. On a common orbital range, stellar velocities and Gaia jointly favor assigning a forced wobble to B by {d[0]['geometric_BA']:.2f} to one. The physical comparison against the known system gives B/0 = {h0['B0']:.3f} and AB/A = {h0['AB_A']:.3f}. An additional orbit on B is unnecessary.

**The 600-day mass constraint depends on the orbit.** With revised HD 206893 positions, a faint circular satellite and one possible circular planet around A, the conditional 99% upper mass is 0.80 Jupiter masses. Omit the Gaia astrometry of A and it rises to 1.66. An eccentric satellite of one Jupiter mass can still fit in an interacting system. Sections 10–12 compare [the measured limits](results/host_continuous.csv), [longer integrations](results/example_span.csv) and a second way to cancel the stellar motion using [simultaneous astrometry of c](results/contrast_calendar_summary.csv).

**The search covers {size['N']} systems, {size['X']} with two Gaia tracks.** Among {nref} reference comparisons the largest B/0 is {peak['B0']:.3f} ({peak['system']}) and the largest AB/A is {peak2['AB_A']:.3f} ({peak2['system']}). We assess CD−35 2722, the Gl 229 binary and the J2325 blend separately. The sample includes unconfirmed companions and objects near the stellar boundary. It cannot support an occurrence-rate estimate. **ε Indi Ba/Bb and G 210−26 B** place useful constraints on massive satellites in restricted period ranges.

**The clearest independent test on a stellar host is J1351.** Three APOGEE visits cut the 1.26-day period share within the stellar model from 6.28% to 0.25%. On J1316 the candidate transit periods depend on the extraction and neither has convincing support from the other surveys. Sections 5–7 describe the wider sample and the new joint tests.

**Where to look.** The [interactive explorer](REPORT.html) compares transits, line-shape treatments, period recovery and possible observing programs. The [full index](results/overview.csv) gives each system’s Gaia IDs, period range and source row. The [public repository](https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs) contains the earlier work. This analysis is in the local `evidence-survey` directory.

## 1. What the absolute astrometry adds

Let A be the primary and B the imaged companion. We fit a wide orbit and known companions in every hypothesis. The signs of a short-period displacement can be checked before any statistical comparison.

| Measurement | Additional body around A | Additional body around B |
|---|---|---|
| Gaia along-scan position of A | Project the wobble of A | Zero direct effect |
| Gaia along-scan position of B, if resolved | Zero direct effect | Project the wobble of B |
| B relative to A | Subtract the wobble of A | Add the wobble of B |
| Another body c relative to A | Subtract the same wobble of A | Zero direct effect |
| Stellar or companion radial velocity | Changes A's velocity | Changes B's velocity |

These predictions hold at fixed subsystem mass and wide orbit in the hierarchical approximation. They apply to the measured light centroid. If the inner object is luminous, its flux can reduce or reverse the photocentre excursion. A relative orbit can be copied between hosts by changing the sign of the displacement. Absolute astrometry, velocities, or a third object's position can then reject one copy. Sparse sampling, orbital inclination, blending and covariance with proper motion determine how much information survives.

**Why Gaia A was missing in the first HD 206893 fit.** The original request failed during DNS resolution (curl error 6). The first search missed the local [batch a102.parquet](https://github.com/phillippro/Gaia-DR4/blob/90359cd1e0169e15730e90cedb4ce2149b37d736/rv-accelerations/HipDR4/al/a102.parquet). The exact source ID is `6843672087120107264`. We recovered it and independently checked [the epoch data](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). Of 96 transits, 56 passed the working cut, with 476 CCD observations. All 56 identifiers match the earlier reduced series. The largest difference is 0.000187 mas. See the [replay](results/gaia_replay.csv) and [earlier retrieval record](../host-test-gaia/METHODS.md). The fit uses A's epoch data and 51 Gaia radial velocities. It has no separate absolute track for HD 206893 B.

### How to read the comparisons

0 means the known system with no extra body. A and B add an inner orbit on the named host. AB adds both. Each ratio is a **Bayes factor**, the likelihood integrated over the stated priors for the numerator divided by that for the denominator. A factor near one can mean that the data have little sensitivity. AB/A is the test for a satellite after allowing an unknown stellar planet. For CD−35 2722 we also quote (Z_B + Z_AB)/(Z_0 + Z_A), with equal prior weight on the two choices for A. Satellite occurrence is a separate prior. A hypothetical 1% prior would rise to {pct(priors()[0]['0.01'])} under the rigid 24-date fit but fall to about 0.04% under the 22-date shape-coupled fit. Neither calculation corrects for selecting this target after the discovery.

## 2. CD−35 2722 B

### Distinct observations and rigid-spectrum extractions

We matched 21 of 22 public nights to the 23 published measurements. Adding only the two publication-only nights, 11 January and 10 February 2026, gives 24. The extra pair contributes one velocity difference with its own zero point. We use two Gaia tracks, relative imaging including our GRAVITY reduction, and velocities of B. Each extraction has its own fit. We average over seven specified noise models with equal prior weight. Each row gives a different use of the same observations.

{table(['Reduction','A/0','B/0','AB/A','B/A','B with A marginalized','Range over repeats','104–123 d'],[[r['name']]+[odds(r[k]) for k in ('BF_A0','BF_B0','BF_AB_A','BF_BA','BF_mixed')]+[f"{r['BF_mixed_min']:.1f}–{r['BF_mixed_max']:.1f}",pct(r['alias110'],2)] for r in (a,b,c)])}

The joint extraction infers a common spectrum, continuum, atmospheric terms and velocities together. Its satellite solution gives a period of **{caption(a,'Pb')} d**, a dark companion mass of **{caption(a,'ms',2)} Jupiter masses**, an RV semiamplitude of {caption(a,'Kb',0)} m/s and a reflex semimajor axis of {caption(a,'alphaB',3)} mas. Values in brackets are 16th–84th percentiles conditional on a companion. The synthetic template leaves appreciable probability near 110 days.

**The information comes mainly from B's velocities.** With 22 nights, the log evidence increase attributable to sky data in the joint extraction is {a['ln_sky']:.3f}, including {a['ln_Gaia']:.3f} from Gaia. The sky data contribute a factor of only {math.exp(a['ln_sky']):.3f}. A stellar planet cannot produce a short-period velocity of B in this model. A moving spectral line pattern on B, instrument effects or an inadequate noise model can still imitate a satellite.

We also learned templates without one observing season, fitted the orbit without that season and tested its predictions. The three groups held out {', '.join(str(x['n']) for x in held())} nights. Their individual predictive factors are {', '.join(number(x['held_factor'],2) for x in held())}. These tests share training data and must be read separately. The original Gaia XML ordering affected a grouped-only sensitivity calculation. The corrected runs sort the transits before grouping.

[Distinct-night accounting](results/cd_unique.csv) · [Evidence](results/cd24_odds.csv) · [Posterior intervals](results/cd24_posterior.csv) · [Sky contribution](results/cd_angular.csv) · [Withheld seasons](results/cd_seasons.csv) · [Noise sensitivity](results/cd24_noise.csv) · [Occurrence assumptions](results/cd24_priors.csv)

{why_profiles()}

{clock_text()}

{chroma()}

{surface_text()}

{dynamic_note()}

{new_data_note()}

### Planning a separate observing campaign

The seven dates in section 9 are preferred for testing the host. These earlier power calculations assume a rigid spectrum. The proposed spectroscopy dates at Paranal are **5 and 20 January, 5 March, 5 September, 20 October and 20 December 2027**. The simulations assume an instrument with a stable velocity zero point and 50 m/s formal errors on B. They include posterior uncertainty and additional scatter. The comparison uses a nominal 1% false-positive rate estimated on simulated controls. The power in each column refers to a distinct test.

{table(['Add two relative positions','Dates in 2027','Power against no B orbit','Power against short alias'],[['Spectra only' if not r['sd'] else f"{r['sd']*1000:.0f} µas per coordinate",' and '.join(d[5:] for d in r['images']) or '—',pct(r['B_TP1_mid']),pct(r['peak_TP1_mid'])] for r in (f0,fc,f1)])}

The 30 µas case is an optimistic precision target. Some simulated predictions in this case have few effective supporting draws. The 100 µas case provides a less demanding comparison. The forecasts condition on the data already used to propose these dates and require separate validation with independent measurements. Instrument availability, allocation and achieved precision remain open.

[Visibility and sky conditions](spectral/design_dates.csv) · [Power and calibration](results/design_refine_power.csv) · [Numerical reliability](results/design_refine_fits.csv)"""]
    if (R/'reserved_contrasts.csv').is_file():
        q=get('reserved_contrasts',tag='rawsegSpline',model='B',obs='RV',first='2027-01-05')
        if q:
            o.append('### Predictions for a common spectrograph\\n\\n'.replace('\\n','\n')+
                'Subtract the velocity of 5 January from that on each later date. The middle column describes physical motion. The last two columns include the conditional noise and 50 m/s formal error on both visits. These differences share a reference date. Their errors are correlated.\n\n'+
                table(['Later date','Physical median (m/s)','Observed median (m/s)','Observed 90% interval (m/s)'],[[x['second'],digits(f(x,'physical50'),0),digits(f(x,'observation50'),0),f"{f(x,'observation05'):.0f} to {f(x,'observation95'):.0f}"] for x in q])+
                '\n\n[All predicted differences, including alternate periods and sky positions](results/reserved_contrasts.csv)')
    o.append(hd_summary())
    more(o,items,tr,note)
    return '\n\n'.join(o)+'\n'

def more(o,items,tr,note):
    order=('legacy_bary','dec_bary','all_bary')
    gl=[one('gl_inner_dates',sample=k,kind='night_shared') for k in order]
    k1=[one('long_mixtures',sample=t,wise=i) for t,i in zip(['independent_blocks','plus_covariance','plus_curvature','plus_curvature'],[0,0,0,1])]
    tt=[]
    for side in 'AB':
        p=one('twin_intervals',case=tr['case'],side=side,model=side)
        tt.append(f"{f(p,'m95'):.2f} on {side}")
    odds_table=[]
    for a in items:
        render=ref(a['system'],a['source'])+(' †' if a['B0'] is not None and int(a['numeric_check']) else '')+(' ‡' if not int(a['scientific_rank']) else '')
        odds_table.append([render,a['period_days'],str(a['Gaia_A'])+' / '+str(a['Gaia_B'])]+[odds(a[x]) for x in ('A0','B0','AB_A')])
    o.append(f"""## 4. The full comparison

The {len(items)} systems include {counts()['primary']} with a single Gaia track and {counts()['X']} with both components measured. The reference rows represent {counts()['A']:,} A transits and {counts()['B']:,} B transits. They retain each system’s original survey model. Later checks in Sections 5–7 use different image and velocity information. The three rows marked ‡ are interpreted separately. The dagger marks the {counts()['caution']} comparisons with a numerical caution on at least one factor. A dash for Gl 229 points to the specific binary analysis below. For CD−35 2722 the table uses the 24-night rigid spectrum. See Section 2 for the much weaker result when velocity responds to asymmetry.

{table(['Target and evidence source','Days','Gaia A / B','A/0','B/0','AB/A'],odds_table)}

The [full index](results/overview.csv) identifies which result was selected, why it was selected and where to look up the fitted values. A zero in the transit column means that component lacks a separate accepted Gaia series in the fit. Ranges and sensitivity differ. For HD 4113 the target is C, for HD 221356 it is D and in ε Indi the two components are Ba and Bb.

{pairs_text()}

### Additional imaging systems

{stellar_spectra()}

- **HD 4747** gives B/0 close to one with three complete GRAVITY fields. Examine the [adjacent-night velocity check](results/kinematics.csv) before assigning any short displacement to an inner companion. A narrow error ellipse at a single interference maximum can be misleading.
- **HD 4113** uses the additional inner orbit of the known planet Ab in the wide fit. C is the substellar target. [Adding a component to C with a second stellar planet in the model](results/both4113.csv) gives AB/A close to one. Numerical path agreement is less precise than that apparent small departure from one.
- **HD 13724** begins with just three historical imaging observations. For the first two GRAVITY visits, MJD 59840 and 60132, a simultaneous fit of the fields gives B/0 = {f(one('map_odds',key='first',case='main'),'BF_B0'):.2f}. The two routes to AB disagree by up to {f(one('map_odds',key='first',case='main'),'closure'):.2f} in log evidence. Interpret small differences cautiously. [Held-out predictions](results/field_prediction.csv) and [full fields](results/map_odds.csv) share the wide orbit.
- **GQ Lup** includes spectroscopy of B. [A direct decomposition](results/gq_attribution.csv) compares the contributions of the imaging, stellar and companion data. Its broad reference search gives B/0 = 1.17 and AB/A = 1.12. A separate [prediction for MJD 59805](results/gq_prediction.csv) starts at B/0 = 0.827 with that date withheld. Reinstating its published ellipse gives 0.946. Replacing it with the field from four science pointings and 0.2 mas registration noise gives 0.869. The trials share the same exposures. Accretion can also change the lines in this young system.

### Independent Gaia tracks

- **SCR J1845−6357** has a strong local preference for putting a prescribed 72-day signal on B. That solution was selected using these data and needs a large inner mass fraction. In the wider mass and period search, B/0 is close to one. See the [local experiment](results/scr_matched.csv), [binary alternatives](results/scr_subpair.csv) and [blind fits](results/scr_odds.csv).
- **AL 189 B** has long-period structure near two years. A binary, a coherent oscillator and slow astrometric errors are competing interpretations. A luminous secondary changes how the centre of light moves. [Local control stars](results/al_field.csv), [out-of-sample checks](results/al_out_of_sample.csv) and [velocity dates](results/al_by_pair.csv) quantify these alternatives. A useful spectrum must identify the component whose velocity is measured.
- **Königstuhl 1 B** has 35 working transits across a long central gap. The long-period model explores 10–8,000 days. Its binary branch has a typical period near 2,830 days, longer than the 1,858-day observing span. It implies a companion of order 19 Jupiter masses. With independent observing blocks it is strongly favored over rectilinear motion. Its advantage disappears when other models can reproduce the curvature.

{table(['Alternative noise and motion models','Small companion / 0','Binary / 0'],[[title,odds(f(y,'BF_B0')),odds(f(y,'BF_binary0'))] for title,y in zip(['Independent blocks','Also correlated errors','Also acceleration and jerk','Same, with infrared check'],k1)])}

The binary gained {f(one('k1_prediction',model='full_4'),'gain_sum'):.2f} in summed log predictive density on four withheld time intervals relative to the straight-line model. A smooth curve gained {f(one('k1_prediction',model='curve'),'gain_sum'):.2f}. Each predicted all four intervals better than a straight line. The small difference cannot establish the orbit. [Prediction by interval](results/k1_blocks.csv) · [Noise alternatives](results/long_mixtures.csv)

- **GJ 1048, 2M1510, J1559+4403 and J1633−6808** extend the independent-track test. The last two include the known astrometric subsystem on A and shared Gaia errors. [Paired solutions](results/hierarchy_odds.csv) and [signal recovery](results/hierarchy_power.csv) show why host discrimination depends on the individual scan dates and the mass regime.

### Gl 229 B requires a different hypothesis

[Gl 229 B is a close binary](https://www.nature.com/articles/s41586-024-08064-x). The relevant test here puts an extra body around **both Ba and Bb**. The existing 12-day orbit is included throughout. Any companion of a single member would require a separate stability model. The initial single-B survey row cannot answer this question.

Seven paired velocities of Ba and Bb constrain the motion of their barycentre. We fit the pairs directly and re-evaluate the interferometric closure phases. With the same calibration model, the pair-only dynamical mass changes as more dates enter. The rows below have a common 300 m/s velocity error per night and allow correlated phases within a night. They use barycentric times and the fixed preliminary parallax. The three rows are nested subsets.

{table(['Last interferometry','Files','Nights','Period (d)','Ba+Bb (Jupiter masses, 16th–84th)'],[[title,z['files'],z['epochs'],digits(f(z,'P50_mid'),5),f"{f(z,'M50_mid'):.2f} [{f(z,'M16_mid'):.2f}, {f(z,'M84_mid'):.2f}]"] for z,title in zip(gl,['April 2024','December 2024','February 2025'])])}

{gl_text()}

[Inner orbit by data selection](results/gl_inner_dates.csv) · [Resolved host alternatives](results/gl_host_odds.csv) · [Stellar controls](results/gl_A_control.csv) · [Observing window](results/gl_instruments.csv)

{indi_text()}

### Luhman 16

**Luhman 16** has two nearby brown dwarfs, so either component can host a smaller companion. We fit the common orbit {note}, the two absolute Gaia tracks ({tr['n_A']} and {tr['n_B']} transits), relative ground-based images and eleven nights of differential velocities. The working likelihood downweights outliers while allowing correlated excursions in simultaneous scans. A broad 10–300 day search gives A/0 = {f(tr,'BF_A0'):.2f}, B/0 = {f(tr,'BF_B0'):.2f} and AB/A = {f(tr,'BF_AB_A'):.2f}. The 95th percentiles of mass conditional on the single-companion models are {' and '.join(tt)} Jupiter masses. These depend on the log-uniform prior on inner mass fraction from 0.001 to 0.10.

An additional [97-day mode](results/twin97.csv) is sensitive to the inclusion of early blue-filter HST images and to the selected period range. Its prior mass is only 2.7% of the broad 10–300 day search. The early 28-, 46- and 214-day peaks do not survive as compelling evidence under the joint orbit. The [evidence comparisons](results/twin_odds.csv) include noise models, Gaia selections and choices of period range. [Conditional distributions](results/twin_intervals.csv) and [path checks](results/twin_runs.csv) report numerical scatter.""")
    if (R/'twin_predict.csv').is_file():
        u=one('twin_predict',fit='extended',comparison='B0')
        o.append(f"The last three HST visits change B/0 from {f(u,'prior'):.3f} to {f(u,'full'):.3f}, a held-out factor of {f(u,'relative'):.3f}. We checked the measurement procedure against the earlier visits. The [comparison with and without the later visits](results/twin_predict.csv) uses each exposure once.")
    o.append(new_work())
    trial=[]
    for n,m,p,num,e in [('HD 206893',.4,500,12,50),('HD 206893',.4,500,16,30),('Gl 758',1,100,16,100),('HD 13724',1,171.4,16,50),('HD 4747',1,277.59,16,50)]:
        r,=[z for z in get('schedule_choices',name=n) if all(f(z,k)==v for k,v in zip('m p visits precision'.split(),(m,p,num,e)))]
        trial.append([n,f'{m:g} / {p:g}',f"{num} / {r['seasons']}",e]+[pct(f(r,k)) for k in ('sky_detect','velocity_detect','detect','recover')])
    o.append(f"""## 8. What would improve the search?

The following are **simulated recoveries**, conditional on an unseen stellar planet also being present. They use the existing observing dates plus new visits to B. The precision column gives µas per sky coordinate and m/s per B velocity. For each design, 1,024 injections are compared to a blind search calibrated at a nominal 1% false-positive rate per target and design. Period recovery requires a detection within 10% of the injected period.

{table(['Host','Jupiter masses / days','Visits / seasons','Precision','Sky','Velocity','Joint','Correct period'],trial)}

[All 624 designs](results/schedule_choices.csv) · [False alarms](results/false_positives.csv) · [Model and assumptions](METHODS.md)

**First priority** is independent spectroscopy of CD−35 2722 B distributed across the competing orbital phases. Pair it with same-frame relative astrometry when the predicted precision is attainable. Use an unchanged velocity reference across seasons, or measure the inter-season offset. The March-to-October 2027 velocity difference is particularly useful for separating the two period ranges.

**For HD 206893**, observe B and c relative to A on the same dates and continue the stellar velocities. A motion on A enters both relative vectors with the same sign. Obtain resolved B velocities where feasible. **For Gl 229**, first check the relative astrometric scale and obtain independent, well-calibrated velocities of both Ba and Bb. For the curved Gaia tracks, longer time coverage and velocity information are more decisive than a finer period grid.

The simulations use an approximate linearized search around the wide orbit. Specific visits require feasibility checks. The 624 designs share data and assumptions. They provide comparisons and their nominal per-design thresholds are not a survey discovery threshold.

{observing_report()}

{(ROOT/'render'/'conditional.md').read_text()}

## 13. Four velocities to test the surviving configurations
{(ROOT/'RV_PLAN.md').read_text().partition(chr(10))[2]}

---

[Analysis map](README.md) · [Numerical checks and assumptions](METHODS.md) · [Run and data provenance](REPRODUCTION.md) · [Source inventory](SOURCES.md)""")
if __name__=='__main__':
    s=main()
    (ROOT/'REPORT.md').write_text(s)
    print('Markdown',len(s),len(s.split()),'words')

