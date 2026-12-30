# Testing the origin of the proposed 0.76-year orbit in HD 206893

Internal preparation sheet · 30 December 2026 · Attachment `monitor.pdf`

## Application

A Monitoring Programme, 12 h total, in two consecutive annual periods. Use Service Mode with six hours in one run per period, 6 × 1 h per season. The provisional design uses May–November 2028 and May–November 2029. The future calls must allow UT monitoring with this configuration. This design does not depend on receiving any earlier time. If pilot data exist, incorporate them once and update the forecasts before applying.

Suggested keywords are extrasolar satellites, brown dwarfs, orbital dynamics and astrometry. A two-period Monitoring Programme is outside the historical Fast Track format.

## Abstract

A tentative 0.76-year residual has been reported in the astrometry of HD 206893 B. Existing stellar astrometry and radial velocities can reject some stellar-planet explanations while still giving little evidence for a satellite over the known system. We propose two seasons of VLTI/GRAVITY observations, pairing the brown dwarf B with the inner planet c at each visit. Their difference cancels a direct displacement of the star. Twelve new positions will test recurrence at the reported period without inheriting a fitted phase, refine the orbits of both companions and constrain massive satellites in the event of a null result. The analysis will distinguish recovery of a periodic displacement from the more demanding step of identifying its host.

## Special remarks and scheduling

Obtain one block in each of six windows per season. The second season samples the candidate at different phases and helps distinguish orbital curvature from the shorter signal. No real-time feedback or change to the sequence is requested. Use the `paired` rows in `results/hd_visits.csv`. The windows below enclose possible UTC midpoint dates, with gaps in some windows. See `valid_mid_dates` for the individual nights. Absolute time intervals specified in p2 constrain start times. Check current UT allocation and restrictions before fixing dates.

| Run | Window | Example UTC midpoint | Screened dates |
|---|---|---|---|
| 2028 | May 04–21 | May 12 09:10 | 13 |
| 2028 | Jun 06–24 | Jun 15 08:50 | 14 |
| 2028 | Jul 13–28 | Jul 19 06:40 | 16 |
| 2028 | Aug 13–30 | Aug 22 04:20 | 18 |
| 2028 | Sep 19–Oct 07 | Sep 27 02:00 | 14 |
| 2028 | Oct 30–Nov 16 | Nov 07 01:00 | 18 |
| 2029 | May 09–21 | May 12 09:10 | 13 |
| 2029 | Jun 06–24 | Jun 15 08:50 | 19 |
| 2029 | Jul 10–24 | Jul 19 06:40 | 15 |
| 2029 | Aug 13–31 | Aug 21 04:30 | 19 |
| 2029 | Sep 23–Oct 07 | Sep 28 02:00 | 15 |
| 2029 | Oct 29–Nov 16 | Nov 07 01:00 | 15 |

## Monitoring justification

The 544-day span covers nearly two cycles. For a circular 0.4 Jupiter-mass satellite and 60 microarcsecond per-axis errors, fitting a quadratic independently to both coordinates leaves only about 3% recovery at a single fixed period in one six-visit season under isotropic orientations. The two-season estimate is 68%. An edge-on orbit is less favourable at 52%. Each season costs 6 hours, including all overheads.

## Duplication with the ESO Science Archive

The published 2019–2025 GRAVITY series motivated the search. In the footprint check the last GRAVITY data were recorded on 8 June 2025. Even if earlier astrometry at the same wavelengths becomes available, the new epochs, the coverage of two further cycles and the accompanying c measurements provide the independent phase test. Recheck the archive, current schedules, pending applications and protected targets before submission.

## Decision before submission

Use new or archival reductions to verify that short observations can approach the precision goals. If errors are near 100 and 225 microarcseconds on B and c, twelve visits alone yield only 15% edge-on power in B relative to A and 2% in B relative to c at 0.4 Jupiter masses. Reconsider a satellite-centred application at those errors. The visit budget would still measure the wide orbits and constrain more massive satellites. Recompute the power over actual allowable seasons. No conditional release of visits is requested after award.

## Analysis commitment

Compare the two known companions alone, an additional stellar planet, a satellite of B and both additions. Use the actual sky scan orientations, stellar velocities and their nuisance parameters with relative B and c visibilities. Include a light ratio, photocentre effects, dynamics and stability checks. Refit the wide orbits in end-to-end null and injection trials, including phase-calibration shifts and missing visits. Treat multiple peaks from a faint field as alternative positions for the same observation.

The primary recovery test uses the predeclared period of 0.76 years and free sine and cosine coefficients along both axes. The 1% threshold in the attachment is local and assumes known noise. Calibrate the statistic against a large ensemble of synthetic null data before interpreting the observations. A broader search must use its own simulated maximum distribution. Do not multiply tests of B relative to A and B relative to c. Quote model odds relative to the known system, host discrimination, phase stability across seasons and mass-dependent recovery separately. If B is detected without decisive attribution, report a periodic astrometric residual of uncertain origin.

## Target and instrument

Enter A as the fringe-track reference in the OB target tab. Use `HD_target.csv`, ICRS epoch 2016.0 with its proper motion. V = 6.69, G = 6.59 and Ks = 5.593. The stellar parallax for pointing is 24.53 mas. K-band contrasts of 1.6 × 10⁻⁴ for B and 8.2 × 10⁻⁵ for c imply approximate magnitudes of 15.08 and 15.81. Use `results/hd_visits.csv` with the correct season to specify the two science positions relative to A. Update the orbit and the fibre centres before preparing the final blocks.

Use VLTI UT1–UT4, four telescopes with GPAO NGS VIS on A, GRAVITY dual-field on-axis, K, MED resolution (R about 500), combined polarisation, metrology ON, no swap. The primary provides the fringe reference. Measure coherent differential phases and companion contrast. Use a stand-alone SCI astrometric OB with internal A references. No calibrated absolute visibility or separate imaging programme is requested.

## Lunar phase and constraints justification

Any lunar illumination with angular separation of at least 30 degrees. Seek clear conditions, turbulence category 30% or better, airmass at most 1.5 and the most relaxed water-vapour setting suitable for K interferometry. The bright on-axis guide star permits natural-guide operation. Stable injection and long coherence time are needed for weak coherent signals in stellar leakage. Retain the greatest allowed hour-angle flexibility after checking delay-line stroke and shadowing. No dark time is required.

## Time justification

One dual-field acquisition per visit. Keep A fixed on the fringe tracker throughout. Take short host references with the science fibre before B, between B and c, and after c. Each reference uses one object and one sky at DIT 1 s and NDIT 16. On B use O O O S with 30 s × 8 frames per exposure. Immediately following the middle reference, measure the Dark Hole at c using a single D with DIT 1 s and NDIT 84. Observe c using O O O S with 10 s × 24 frames per exposure, with sky last. The three c object exposures including ordinary overheads take 840 s within the 15 minute correction interval. B lies outside the Dark Hole separation range. Reconfirm sequence legality, S/N and the exact charge with current p2 before submission.

The ordinary integration sum is 2,016 s, comprising 720 s per companion, 480 s of companion skies and 96 s of stellar references and skies. Add 800 s for acquisition, 14 ordinary exposures at 40 s overhead each and a 184 s Dark Hole allowance including its measurement. The estimated total is 3,560 s per visit. Request 1 h per visit. If live sequencing would exceed 60 minutes, shorten the B sequence before submission and recompute the forecast. Do not drop the calibration at c to gain time.

The Hinkley et al. K contrasts exceed the simple 12-minute photon-noise extrapolation of the 100 mas contrast benchmark reported in the GRAVITY manual for a bright star. That extrapolation is illustrative and is least applicable below 100 mas. At 2.2 μm a 0.5 mas uniform disc for A would have a visibility amplitude of at least 0.975 over the projected baselines to the quoted precision. This visibility check assumes the stellar diameter. A primary nearly unresolved by the fringe tracker does not guarantee astrometric precision on the two faint companions.

## Telescope justification

The subarcsecond companion pair requires a differential phase reference and the light collection of the four UTs. GRAVITY can measure the two fields relative to one reference star in a single sequence. Its medium spectral resolution reduces bandwidth loss across the primary-to-companion separations. The small separation of c motivates Dark Hole suppression. We will fit the orbital motion of c and will not assume it is inertially fixed.

## Observing mode justification

Use Service Mode with one precomputed SCI block per visit. Scheduling flexibility within each window is important because the UTs are shared and conditions affect astrometric accuracy. A continuous visitor run would miss the requested baseline. No decision or change to an OB will be requested in real time.

## Calibration request

Use the standard calibration plan with host, sky and Dark Hole measurements included in each science block. No additional calibrator is requested for these phase-referenced astrometric data. The host determines the reference spectrum and phase zero point. Fit the leakage on each baseline, retain correlated astrometric errors, and compare subsets of exposures. Transfer the B and c measurements to the same epoch before any differencing.

## GTO and survey target duplication

The public Period 118 GRAVITY+ list available for this check contains no explicit HD 206893 entry but has seven entries pending target identification. An absence of duplication cannot be certified. Recheck named objects, protected positions, ongoing surveys and approved programmes for the actual call. Use N/A in p1 only after confirming that there is no conflict.

## Background experience and related time

Complete from the actual investigator roster. Record genuine experience in VLTI observation planning, GRAVITY high-contrast reduction, covariance analysis and multi-body dynamics. Identify who will review the reduction independently. Enter actual related awards, applications and publications in the relevant fields. The two applications have different objectives and non-overlapping visits. Disclose the relationship and any resulting data, and check the applicable restrictions on related science.
