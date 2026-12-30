"""Interpret the follow-up tests without replacing any reference search."""
from extension import *
from current import grid
def surface_text():
    e=[r for r in contrast()if r['code']=='emp']
    rows=[[str(round(float(r['cap'])*100))+'%']+[f"{r[h]['loss']:.2f}"for h in ['zero','published']] for r in e]
    return f"""### Can a rotating surface mimic the orbital signal?

One simple brightness difference between the two halves of the disk can shift the centroid. It predicts the wrong sign for the observed line asymmetry. A flexible model of four rotating strips on each side can match the velocity, skew and a temperature-sensitive response both with and without the proposed orbital motion. Yet each fitted surface predicts a **positive** change of velocity with wavelength, where we measure a **negative** change. Learning a surface in one half of the spectrum also fails to predict the other half.

Require the same surface and velocity to explain both halves of the spectrum. Allow surface contrasts to change with wavelength. The table shows the larger loss in the two bands after inserting and measuring the fitted map. In this example a value below 33.80 fits inside the two reference uncertainty regions.

{grid(['Maximum change of a local mixture weight','No orbital shift','Published shift of 318.48 m/s'],rows)}

The shift helps under the more restrictive surface model. At the larger cap either shift fits. When changing the local line spectrum, four of eight models admit both shifts, two admit just the published shift and two admit neither at 70%. The surface changes were allowed to follow the proposed 171-day waveform. They would require a physical mechanism to stay coherent for so many rotations. A model passing this test is a possible explanation of the selected statistics. It has no measured prior probability here.

[Line measurements](results/cd_surface_steps.csv) · [Withheld coefficients](results/cd_pattern_held.csv) · [Common surface test](results/cd_split_replay.csv) · [All bounds](results/cd_split_tests.csv) · [Methods 102–104](METHODS.md)"""
def new_work():
    w=surveys();d=survey_stats(w)
    hz=hip()
    info=tracks()
    trans=times()
    s=[[r['mass'],f"{100*r['median_host']:.1f}%",f"{100*r['median_moon']:.1f}%",f"{r['max_count']:,} / 2,048"]for r in d['rows']]
    ftab=[[r['name'],r['IR'],str(int(r['A_epochs']))+' / '+str(int(r['B_epochs']))]+[f"{r[k]:.3f}"for k in ['before','BF_A0','BF_B0','BF_AB_A']] for r in ir()]
    btab=[[r['name'],int(r['coadds']),int(r['red']),f"{r['update_AB']:.5f}",f"{r['unit_low']:.3f}–{r['unit_high']:.3f}"]for r in optical()]
    j=[[r['name']]+[f"{r[k]:.3f}"for k in ['Abefore','A','B','AB','match']] +['yes' if r['warn'] else ''] for r in info]
    bands=[[r['period'],('Published' if r['kind']=='pub'else 'Gl 752')+(' · 70'if r['vis']=='all'else ' · 57'),
          f"{100*r['initial_fraction']:.4f}%",f"{100*r['final_fraction']:.4f}%",f"{r['multiplier']:.4f}"] for r in aliases()]
    cross=[]
    for r in trans:
        t=r['sky']['free_0.0_1.0']
        cross.append([f"{r['period']:.5f}",f"{r['tail'][0]:.3f} / {r['tail'][1]:.3f}",f"{r['free']['factor']:.3f}",f"{r['free']['field_p']:.3f}",
          f"{t['sky_bothA_min']:.5f}–{t['sky_bothA_max']:.5f}",f"{t['joint_bothA_min']:.4f}–{t['joint_bothA_max']:.4f}"])
    return f"""## 5. The 34 additional pairs

These fields add 2,589 primary and 2,181 companion transits, 1,981 nearly simultaneous pairs of measurements and 709 stellar velocities across 21 fields. We verified the Gaia archive records against a second extraction, then fitted the absolute motion of each source with a common distance and correlated errors where appropriate. Some sources have multiple components or poor image quality. J2325 is a blend control. The tabulated initial survey fits and the more specific analyses below reuse measurements and must be interpreted separately.

The wide sample spans B/0 of {d['B0'][0]:.3f}–{d['B0'][1]:.3f} and AB/A of {d['AB_A'][0]:.3f}–{d['AB_A'][1]:.3f}. Its typical posterior 95th percentile on satellite mass is **{100*d['ratio'][1]:.1f}% of the corresponding prior percentile**. Such a limit is dominated by the assumed mass distribution.

### Host assignment and discovery give different answers

Inject 2,048 signals per system, period band and mass setting at the true visit times. Two comparisons supply the exact orbital waveform and choose between two models with equal prior odds. The last column searches both stars over unknown periods, requires a peak over the calibrated threshold and recovery of the injected period to 10%. The middle columns are medians over the 102 system and period cells in the shared-error analysis. The last column gives the **best** cell, including chance period matches.

{grid(['Input mass','Choose B over matched A','Choose B over zero','Best blind recovery'],s)}

The 20% experiment is a large-mass stress test of the small-mass approximation. The stellar copy can also exceed a planet mass. At fixed displacement the planet on A often predicts a much larger detectable stellar velocity. Rejecting it still leaves the no-extra-body hypothesis. In an experiment with HD 164507, even pure noise almost always preferred B over the imposed stellar orbit by more than 100 to one for the tested one-Jupiter-mass, 100–300 day signals.

[Additional targets](results/cold_index.csv) · [Gaia replay](cold/raw_check.csv) · [All 1,836 experiments](results/cold_injections.csv) · [False-alarm calibration](results/cold_calibration.csv) · [Methods 60–67](METHODS.md)

### Tests of individual systems

* **HIP 54597.** TESS measures a 2.347718 d dip of about 160 ppm. Every tested spatial reduction favours A over B. A blend near A remains possible. The stellar velocities favour a term at the prescribed time by {hz['T']['factor']:.2f}. A matched astrometric displacement favours B over A by {hz['B_match']['factor']:.0f} to one, with a numerical caution on the stellar denominator. But B/0 is {hz['B']['factor']:.5f}. Allowing the transit signal and another planet on A changes the additional satellite factor to just {hz['ABT_AT']['factor']:.5f}. [Locations](results/toi_sources.csv) · [Four orbits](results/hip54597_four_contrasts.csv)
* **HD 164507.** The 19.357 d peak implies roughly 2 mas if unrestricted. For the nominal 80–83 Jupiter mass host a dark 13 Jupiter mass perturber gives about 0.20 mas. The apparent peak also fails to predict withheld blocks of visits in an unrestricted search. Adding an independent planet on A changes the log increment for B from 0.0503 to 0.0505. [Scale check](results/benchmark_masses.csv) · [Pixel analysis](results/hd164507_windows.csv)
* **HD 76945.** Slow motion on A changes an apparent periodic peak. The long orbit depends on the treatment of older positions and calibration. Adding an orbit to B gives only about 0.002 in log evidence. [Longer periods](results/cold_long.csv)
* **G 124−62 BC, J1347 and J1316 B.** The Gaia image shape is useful when B is itself a pair. The two candidate hosts predict distinct changes in the absolute position and internal separation. The ratios for adding a satellite to either resolved member range from 0.955 to 1.047 in the reference nonlinear tests. [Methods 71–79](METHODS.md)
* **J2325.** All 209 retained A transits carry a blending or multiple-peak flag. Treating another catalogue entry as independent would reuse observations. Scan-angle terms change the apparent 161 d modulation. Adding stellar spectra to the image model supplies very little extra leverage on a satellite. [Methods 80–92](METHODS.md)
* **USco 1610−1913.** The close primary binary affects the separation assigned to B. The two Kepler target names share detector pixels. Compare the spatially resolved modulations and the dedicated injection tests before treating a periodicity as motion of B. [Methods 46–50](METHODS.md)

## 6. Independent velocity information on both sides

We searched [SDSS DR17](https://www.sdss4.org/dr17/) for 158 Gaia sources across the survey. The 31 infrared visits of ten objects include six already used in J1559. For each new time series use a separate spectrograph zero point, estimate the error floor from other stars on the observed plates, and preserve the orbital direction across instruments. The velocity reductions for a given observation are alternatives.

### J1351+4157

Three archival APOGEE visits of the primary vary by only 27 m/s before calibration. We used 77–84 comparison stars for each pair of dates and a floor of 85 m/s. Each row uses the same two absolute position series, the same 70 Gaia stellar visits and a 1–13 Jupiter mass prior. The last host comparison imposes the same relative wobble. The warning column applies to that matched calculation.

{grid(['Gaia RV input','A/0 before','A/0 after','B/0 after','AB/A after','Matched B/A','Warning'],j)}

With the Gl 752 template the matched B/A reaches {info[1]['match']:.2f}. B/0 in that same restricted comparison is {info[1]['MB']:.3f}. APOGEE rejects many stellar orbits while barely changing evidence for a satellite.

The two narrow Gaia peaks provide a direct prediction test. For each frequency within 1/1,900 cycles per day of the selected peak, integrate the same orbital and noise model. The shares below are fractions of the stellar model's probability over period, conditional on a planet. The last column is the multiplier on the stellar factor within the chosen interval.

{grid(['Period, days','Gaia reduction · visits','Share before','Share after','Multiplier'],bands)}

The 1.26-day published-velocity result uses a second integration with more proposals in the narrow region. Its seemingly large conditional factor of 371 drops to 3.41 with APOGEE and varies with the adopted error floor. These windows were selected with Gaia. The broad-domain factors in the previous table include the cost of searching other periods.

[Plate controls](results/sdss_plate.csv) · [Integrated ratios](results/infrared_change.csv) · [Timing intervals](results/sdss_alias_change.csv) · [Refinement](results/sdss_focus_change.csv) · [Methods 105–106](METHODS.md)

### Five more stellar velocity tests

{grid(['System','New visits','Gaia A / B','A/0 before','A/0 after','B/0 after','AB/A after'],ftab)}

The main calculation retains the original prior and adds pericentre and planetary mass restrictions. Two FU Tau visits are flagged. LP 465−70 has a weak visit and TYC 813-243-1 has a close image. In J0207, a different noise assignment gives A/0 of 10.69, but 10 of 36 controls are at least as discrepant and independent detector fits give A/0 of 0.705. None of these changes supplies convincing evidence on B. [Controls](results/sdss_external_ranks.csv) · [Alternative fits](results/sdss_joint_selected.csv)

### Five companions with repeated optical spectra

The 11 coadded spectra combine 49 red exposures. We retained their individual times. Comparisons of 482 other stars give a −15.13 ± 0.60 km/s offset for a common change of spectral classification between SDSS and BOSS. After correction J1316 B's apparent −13.87 km/s change becomes +1.25 ± 10.66 km/s. These velocities are too noisy to test most satellite orbits.

{grid(['System','Spectra','Exposures','Multiplier on AB/A','1 Jupiter mass envelope'],btab)}

The envelope bounds the multiplier for any allowed sky orientation at periods of at least ten days and eccentricities at most 0.8, with a free velocity offset and equal orbital signs. It assumes one moving spectrum. LP 216−41 has a questionable match and a numerical caution. LP 312−49 has a longer orbit on B. TYC 813-243-1 and J1316 may contain blended sources.

**TYC 813-243-1 combines all four measurement types.** The 59 A and 62 B Gaia positions and 13 Gaia stellar velocities give a reference AB/A of 0.983. Including three infrared measurements of A gives 0.987 on the full prior. Then adding three optical spectra of B yields 0.982. A satellite remains unconstrained.

[Calibrations](results/sdss_op_scatter.csv) · [Coadds](results/sdss_op_dates.csv) · [Both sources](results/sdss_op_combined.csv) · [Methods 107–109](METHODS.md)

## 7. Does the same dip recur in another survey?

The first TESS search on B in J1351, J2325 and J1316 gives no convincing transit. A 14.33 d timing in J1316 partly coincides with an event in the 68.98 d archive alert on A. The older sector also contains a brightening located near A. The aperture throughput makes the full alert depth hard to assign to B. Including the high-background images and a nearby source moves the leading deficit to 9.19 d. There B fades while the neighbour brightens, leaving a combined deficit of just 1.93 standard errors.

The table uses the two selections from overlapping TESS images. The two blind-search tails compare to the largest peak under 0.45 and 2 d block sign changes. The ZTF test remeasures flux on archived images even when the target drops below the catalogue limit. Its field tail allows the same improvement at any tested position. The last columns add Gaia at the **same draw** of conjunction time as the ZTF prediction, assuming one Jupiter mass, a circular transiting orbit and a separate planet allowed on A.

{grid(['Days','TESS tails','ZTF factor','ZTF field tail','Gaia multiplier','Joint external factor'],cross)}

Both joint factors condition on the local TESS times. They exclude any discovery evidence from TESS. The expected sky amplitudes of 10–15 µas are below the sensitivity of these data. The expected semiamplitudes of about 0.51–0.66 km/s refer to an individual member of B. Resolved spectroscopy could test this scale.

In 128 simulated transits for a 50 Jupiter mass source at 24 electrons/s, the search recovered 17 at a radius ratio of 0.20 and 69 at 0.30. With random inclinations the corresponding recovery estimates are 1.2% and 3.6%. The search cannot rule out small moons. The assumed source brightness, inclination and identity matter.

[TESS searches](results/tess_transits.csv) · [Restored images](results/reopened_null.csv) · [Neighbour check](results/selected_channels.csv) · [Transit recovery](results/tess_recovery.csv) · [Forced flux](results/forced_phases.csv) · [Joint results](results/timing_ranges.csv) · [Methods 93–101](METHODS.md)"""

