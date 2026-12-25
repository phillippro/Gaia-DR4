# Reproducing the review lists

[Overview](README.md) · [Report](RV_Gaia_supervised_20261224.pdf) · [Selection functions](review.py) · [Verifier](verify.py) · [Tests](test_review.py)

## Data and units

The **24 December 2026** snapshot uses the combined ground-based RV archive and Gaia DR4 [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). The original RV archive treats dates as BJD TDB and converts to TCB. Per-instrument time and unit conventions still need review. Observed tables contain fit diagnostics and summary statistics. The separate simulation directory contains derived synthetic results.

A folder can represent the same object as another folder. Among 8,184 recognized folders, 4,818 had an assessed blind search. There were 1,642 periodic alerts and 560 trend alerts, with overlap. Provisional Gaia associations covered 6,597 folders and 5,741 distinct DR4 IDs. Source eligibility, duplicate handling and signal selection yielded a queue of 1,278 IDs. The starting sample included RV alerts, RV trends, Gaia catalogue periods and catalogue accelerations. The catalogue could trigger selection. The blind RV search received no catalogue orbit as a seed.

| Unit of analysis | Count | Notes |
| --- | ---: | --- |
| Queued sources | 1,278 | One time series per source |
| Fits returned | 1,277 | HD168525 had 11 usable Gaia visits of 64. The minimum was 15. |
| Reviewable sources | 1,274 | WASP-107, GJ113 and GJ1125 had discrepant host positions. Suspect IDs and orbit values are omitted from [holds.csv](results/observed/holds.csv). |
| Joint score ≥10 | 826 before holds, 825 after | GJ113 was above this threshold. |
| Initial RV trends | 230 before holds, 229 after | WASP-107 was one of these. Neither main list contains a held source. |

In [screen.csv](results/observed/screen.csv), keep `source_id` as text. Split `trigger` on the literal separator ` | `. Only an exact `RV` token represents a periodic alert. `n_RV` counts velocities and `n_Gaia` counts visits. Periods are in days. `original_P_days` is the original joint solution used for consistency tests. `P_days` includes preferred-model optimizer retries. The retries did not change the joint threshold decisions. The two noise-model periods and success indicators retain the original selections. Some exported floating-point diagnostics are rounded to 12 significant digits. Source identifiers retain every digit.

## Period screen

The blind RV grid ran from 1.1 days to 1.5 times each RV baseline, with five samples per independent frequency interval and a limit of 120,000 grid points. The joint fit allowed periods up to 1.5 times the longer observing baseline. Each search compared independent errors, denoted MA(0), and first-order moving-average errors, MA(1), with and without a slope. The RV alert used the slope models. The best half-BIC gain had to reach 10, the MA(1) gain had to reach 5, and the two peak frequencies had to differ by less than the larger of 5% of the MA(0) frequency and one inverse RV baseline.

The verifier starts with the recorded RV alert. [periodic.csv](results/observed/periodic.csv) requires all the following conditions.

1. An RV alert and `half_delta_BIC` ≥10. This joint score is half the difference between the best no-orbit BIC and the best one-orbit BIC.
2. Gaia covers at least 1.5 cycles at the RV period. For the joint period divided by the RV period, and for the MA(1) joint period divided by the MA(0) joint period, the absolute difference of the ratio from one must be below 0.05.
3. `gaia_dlogL_original_orbit` ≥10. This is the in-sample gain in Gaia log likelihood at the original joint orbit.
4. The RV period improves out-of-sample prediction of Gaia measurements with both the standard and accelerated baseline. At the fixed RV period, four circular-orbit coefficients are fitted to the along-scan projection. The baseline includes position, proper motion, parallax and colour terms. The second baseline adds two components of angular acceleration.

For each baseline, both grouped tail fractions (`burst_tail`, `month_tail`) must be ≤0.01 and `cv_reduction` must be positive. The prefix `acc_` marks the second baseline. Each tail uses 9,999 sign changes of leverage-adjusted residuals. Bursts are groups of visits with consecutive gaps of at most three days. The other grouping uses fixed 28-day bins. CV is one minus the ratio of total weighted squared prediction errors with and without added orbital terms, leaving out each burst in turn. The jitter used for these tests is fixed from the no-orbit fit. The selection and the joint likelihood reuse data. The tail fractions do not control survey-wide false discoveries.

`K_mps` is RV semiamplitude, `ecc` is eccentricity, and `inc_deg` is inclination in degrees. `mass_mjup_fixed_host_dark` is conditional on the fixed host mass in solar masses and a dark secondary. A luminous secondary can bias photocentre-based mass estimates. The `flags_at_original` field preserves model and data warnings. The activity and offset columns refer to checks at the fitted period. Blank warnings are unassessed.

## Independent change in velocity and sky position

[trends.csv](results/observed/trends.csv) uses a separate RV slope comparison and a Gaia-only curvature test. The RV score is half the BIC difference between the best constant and linear no-orbit models. Require a score of at least 10. Add east and north quadratic terms to the Gaia motion model, with time centered on the mean epoch and measured in years. Require both grouped tail fractions ≤0.01, positive held-out error reduction and nuisance parameters inside their bounds. These diagnostics use the `curve_` prefix in the screen. No minimum number of orbital cycles is imposed.

Slopes are signed m/s per year. Sky accelerations are in mas per year squared. `se_east_fixed`, `se_north_fixed` and `cov_en_fixed` assume fixed weights. The two axes are components on the tangent plane. `cv_reduction` in the trends table compares quadratic with linear sky motion. `original_orbit_minus_accel_logL` compares the original orbit to quadratic motion in sample. Only 27 of 111 improve by at least 10. The 24 catalogue acceleration flags among the 111 are separate from this likelihood comparison. Of 27 original catalogue acceleration plus RV trend matches, three failed the measured curvature test. The on-sky and RV slopes can come from different companions or observing intervals.

## Other derived tables

| Table | Purpose |
| --- | --- |
| [follow_up.csv](results/observed/follow_up.csv) | Target-specific checks for the union of both lists. The order carries no discovery ranking. |
| [catalogue_periods.csv](results/observed/catalogue_periods.csv) | 208 RV alerts with a Gaia catalogue period. Of these, 103 have an absolute RV-to-nearest-catalogue period ratio difference from one below 0.05. |
| [unlabelled.csv](results/observed/unlabelled.csv) | 95 fits with no original input label or Gaia catalogue period, successful original preferred and null optimizations, joint score ≥10 and both period agreements. Later catalogue and literature matches leave membership unchanged. |
| [literature.csv](results/observed/literature.csv) | Ten targeted paper checks, including eight period matches and two known imaged companions. This is a partial literature review. |
| [long_periods.csv](results/observed/long_periods.csv) | 20 hosts with a listed period exceeding the blind RV ceiling. Fit the longer orbit before interpreting any shorter signal. |
| [offsets.csv](results/observed/offsets.csv) | 21 alternative instrument-offset fits. Seven scores fall below 10 and 12 periods move by at least 5%. The groups can overlap. |
| [pilot.csv](results/observed/pilot.csv) | A separate 20-system pilot with 50 orbit rows. The key is target, noise order `q` and orbit. Six systems have no recorded warnings in either noise family. The period windows for some pilot fits used prior information. |
| [hip48411.csv](results/observed/hip48411.csv) | Posterior quantiles for the targeted 45-visit fit (`main`), 51-visit alternative (`agis`), sensitivity models and RV-only comparison. Masses are in Jupiter masses. |
| [rv_followup.csv](results/observed/rv_followup.csv) | Posterior quantiles for three exploratory RV leads. `split` allows a PFS zero-point change. Minimum masses use the edge-on convention. See report pages 7–8. |

The [Exoplanet Encyclopaedia](https://exoplanet.eu/catalog/) comparison used its 24 December 2026 CSV snapshot of 8,777 objects. A unique name or alias and a position within 2 arcseconds at the Gaia reference epoch or propagated to J2000 gave 170 host associations. Among these, 127 fitted periods agreed with at least one listed period to 5%. `POSITION_ONLY` and `CHECK_POSITION_OR_ALIAS` remain unresolved. A missing association provides no evidence of novelty. The catalogue snapshot SHA-256 was `0a04d0bdf8f41a974a4bef256448be3f1cc7142332f4c82b3faa0b8f102ac151`.

## Synthetic trials

The [compressed diagnostics](results/simulation/trials.csv.gz) use 50 numbered schedules with 100 attempts per schedule. Trials 2599, 4323 and 4699 had no starting period in the supported domain. Of the 4,997 returns, 51 had orbital optimizer warnings. `optimizer_pass` includes 995 no-companion trials and 3,951 injections. `all_returned` also includes the 51 warnings. The slope and curvature tests use all returns because their own fits were assessable.

The four noise designs were independent noise, correlated MA(1) noise, a drifting activity surrogate and an instrument offset. Injected periods were log-uniform within the short (2–30 days), medium (10–65% of the RV span), long (70–99%) and partial (105–145%) bins. `amplitude_bin` gives the nominal semiamplitude in units of the median simulated RV uncertainty, with an upper cap of 2,000 m/s. The null bin has no injected orbit. Fixed-period sky columns are blank where no RV alert triggered that test.

- [period_recovery.csv](results/simulation/period_recovery.csv) gives selection and correct-period counts. A recovery requires a selected joint period within 5% of the injected period. `rv_alert` and `sky_at_rv` are separate diagnostics. `rv_joint`, `cycles_and_period`, `stable`, `stable_gain` and `review` give the cumulative cuts. All recovery columns use the joint fit period, including rows grouped by an RV alert.
- [trend_recovery.csv](results/simulation/trend_recovery.csv) measures how often both changes pass. A pass alone says nothing about period recovery. The 95% Wilson intervals summarize pooled trials. Reused schedules and the imposed simulation design limit any extrapolation.

The [verifier](verify.py) and [selection code](review.py) reproduce these statistics from derived diagnostics. Reconstructing the time series, redoing the original RV period search, refitting the orbits or generating new injections requires the original data and research environment.
