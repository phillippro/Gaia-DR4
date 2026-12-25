# Decisions to record before a confirmation test

Use this as a working document. The pilot has already been inspected. Nothing in this package constitutes a preregistration or a blind external test. Save a dated copy with the agreed choices, record amendments and keep the original. All thresholds below are proposals.

## 1. Write down what would change the conclusion

The primary question is whether a localized excess at `a_s = 2.7 M au` adds predictive information beyond a smooth background that may have a common period feature. Here `M` is stellar mass in solar units. Report the expected number of companions per star per dex in log radius and log true mass. Report the fraction of systems with at least one such companion separately. Throughout the study, orbital radius means the relative semimajor axis.

| Decision | Proposed starting choice | Record before release of external outcomes |
|---|---|---|
| Scope | Stellar mass 0.6 through 1.4 solar, log g above 3.9. Primary true mass [5,20) Jupiter and a in [0.1,20) au. Include nuisance populations outside these bounds. Secondary mass [0.3,5). | Stellar scale, metallicity errors, gravity source, inclusion rule, sensitivity at boundaries and versioned system IDs. |
| Relative radius | x = log10(a / a_s). Primary Gaussian width 0.075 dex. Count diagnostic bands with edges −0.225, −0.075, 0.075, 0.225 using inclusive lower limits. | Widths for sensitivity only, any exclusions and units of occurrence. |
| Background | Broad broken power law with free turnover and mass dependence. Also test a regularized spline. Fit separate survey terms and continuous host covariates. | Priors on turnover, slopes, spline knots and penalties after simulation checks on broad and shallow peaks. |
| Comparison | Smooth, fixed P, fixed a, free common P and a model allowing both common P and nominal line. Also examine a free normalization and exponent, and externally predicted disk histories. | Free parameter ranges, mixture constraints, width priors, common set of tested targets, simulation grid and exact scores. |
| Data roles | CLS and the Gaia samples in this release are for development. Assign an audited external survey for prediction. Keep all measurements of one physical system together. | Programme, inclusion and follow-up policies, shared IDs and exposure links, access history, data cutoff, training and test hashes. |
| Evidence | Require an externally predictive localized component, then test its movement, then compare to disk predictions. Report an unresolved result when these tasks cannot be separated. | Effect size, target false-positive rate, minimum power, calibration precision and interpretation of a failed diagnostic. |

Report the peak height above the background, its integrated excess in a specified band, and uncertainty in both. If there are two components, state whether the height is relative to the smooth baseline or to the combined smooth and common-period terms. For a missing or weak excess, report upper limits under named priors and verify their coverage in simulated surveys. If coverage fails or a posterior simply repeats its prior, label the constraint uninformative.

## 2. Build an analysis table with one row per system

Use strings for every name, HIP ID, source ID, transit ID and exposure. Retain original catalogue keys alongside canonical component and system IDs. The input CSV, TSV and gzip files below are relative to `rv_feasibility/inputs/`.

| File | Correct link and measurement | Required check |
|---|---|---|
| `stars.tsv` | CLS `name` to the worklist `name`. Mass and uncertainty in solar units. CLS parallax is in arcseconds. | Preserve the supplied catalogue selection for reproduction. Re-evaluate component identities, stellar-scale uncertainty and metallicities for population work. |
| `velocities.tsv.gz` | `name`, archive `jd`, `mnvel` and `errvel` in m/s, activity `sval` and instrument `tel`. | Verify time convention, instrument eras and barycentric correction. Empty activity is unavailable. Keep k, j, apf and lick separate initially. |
| `transits.tsv` | Join `source_id` to `dr4_id`. Require unique (source_id, transit_id). Use `t_ast_yr` relative to J2017.5, `psi` in radians, `plx_factor`, `ast_obs` and `ast_err` in mas. | Convert the epoch to the common timescale. Model proper motion, field residuals, perspective and a validated noise scale. The supplied AL data still contain astrometric motion. |
| `motion.tsv` | Join `hip_id` and `gaia_source_id` to `hip` and `edr3_id`. Preserve motion correlations, separate reference epochs and frame terms. | Do not join EDR3 directly to a DR4 identifier. Five paired targets changed ID. Use the summaries for checking until DR4 covariance is justified. |
| `dr4.csv` and `dr4more.csv` | Gaia metadata by DR4 source. | Check brightness, neighbours, colour, multiplicity diagnostics and the provenance of each prior. Avoid fitting Gaia's own parallax estimate as an independent prior on its source scans. |
| `signals.tsv` and `periods.tsv` | Published CLS orbits and OpenOrbit comparison periods. | Keep out of the blind search and use after the search to diagnose aliasing and attribution. |

The combined RV archive has 87,771 selected rows. The transit file includes additional observations of neighbours and stars awaiting review, so only a keyed subset belongs to the 490 matched schedules. A count of 36,502 retained visits should result. Passing a transit-count cut does not ensure a usable orbit. Maintain a missingness flag for each channel.

### Same-time measurements

The source table is [legacy_data.csv at the pinned release](https://github.com/leerosenthalj/CLSI/blob/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/legacy_data.csv). Its Git blob identifier is `6e5649431a82f2dc44e40f389be7327ae3cd8a20`. The file `background/cls_repeated_rows.tsv` preserves the original index, `obs` and `cts` as well as the measurement fields for all 511 rows in repeated groups. The verifier can compare the full original CSV using `python3 -B tools/prepare.py --cls-csv /path/to/legacy_data.csv`.

- `worklists/same_time_rv.tsv` uses the one-based decompressed line including the header as `rv_file_line`. `source_index` is the original CSV index field. All values except the index must agree to flag an extra identical record.
- The 255 repeated keys on 37 stars contain 251 extra identical rows. The five mixed groups involve HD 157214, 164922, 185144, 19373 and 22049. HD 164922 at JD 2455880.753778 has distinct exposure IDs `bj137.606` and `bj137.607`. Combining by timestamp alone loses that distinction.
- Proposed default for verified repeated copies is to count one exposure. Keep genuinely distinct exposures, allow correlated same-night errors and retain ambiguous rows with an explicit dependence model. Compare with all archived rows and with instrument-night averages. Carry the chosen rule into every injection. Never edit the supplied observations.

### Time windows

`worklists/sampling.tsv` contains five planning periods for each of the 490 stars. The four radius-based periods use a 10 Jupiter-mass tracer, 1,047.35 Jupiter masses per solar mass and 365.25 days per year. The outer point is `a_s × 10^0.15`. For each channel take the last minus the first retained epoch and divide by the test period. The optional phase check also requires the largest circular gap in observed phase to be at most 0.25 cycle. It includes the wrap-around gap. Repeats at exactly the same time do not affect either metric. These are scheduling diagnostics only.

## 3. Validate the orbit machinery before a survey run

1. Verify time transformations on at least two stars against an independent implementation. Reproduce a pure east signal, a pure north signal, the parallax-factor term and the RV sign. Check identical fitted predictions after a shift in common reference epoch. For a relative periastron angle use the primary RV periastron angle offset by π.
2. Use one physical stellar prior per system. Fit parallax and stellar uncertainty jointly where possible. Allow for how changes in stellar mass move the predicted snow line, the fitted semimajor axis and the inferred companion mass together. Resolve flux contamination and compare no-companion, trend, multi-orbit and luminous solutions.
3. Keep the five named benchmarks separate from selection of the ordinary trial. The latter excludes benchmarks, sorts the remaining paired targets within stellar group by archived RV count and name, divides them into three equal-count ranges, and takes the three smallest deterministic hash ranks in each group. This avoids using published planet labels to choose the 27 names. The schedules can still reflect adaptive monitoring.
4. For validation, propose holding back the final 20% of the RV time span on each benchmark. If that leaves no informative points, specify an alternative time-block rule based on dates alone. Propagate uncertainty in offsets for new instruments. Log predictive scores per withheld block and inspect changes under leave-one-instrument-out fits. A failure to predict is informative.
5. For chain-based fits, a starting numerical goal is rank-normalized split R-hat below 1.01 and at least 400 bulk and tail effective draws for each reported quantity. Inspect aliases explicitly. These criteria cannot rule out missed modes. For evidence calculations compare independent seeds and tighter tolerances until the uncertainty in model weights is small relative to the claim. Refit unstable importance weights. Classify unresolved cases explicitly.

For the first five fits return an RV plot, a time-ordered along-scan residual plot, alternative orbital tracks, held-out predictions and the joint posterior in period, true mass, inclination and eccentricity. Compare the probability of mass above 20 Jupiter masses and the probability in each radial interval under each data combination. A non-detection of reflex motion remains informative when its likelihood is calibrated.

## 4. Run the proposed injection trial

`tools/trials.py` generates **input parameters only**. The two tables in `trial_inputs/` are synthetic design files. Search software should see the simulated measurements and the case index. Keep `truth.tsv` and the code that generated a specific realization outside the blind analysis. This public seed is for development. Create a fresh hidden key and hold out independent stars for a formal assessment.

| Per star | Purpose | Parameters |
|---:|---|---|
| 32 | Broad coverage | Two per cell in four mass bins with edges 0.3, 3, 10, 20, 80 Jupiter masses and four radius bins with edges 0.1, 1, 5, 10, 30 au. |
| 24 | Resolve the local feature | Two per cell in the same four mass bins crossed with the three nominal radial bands. |
| 4 | Annual ambiguity | One per mass bin near the one-year parallax degeneracy. |
| 4 | Mass transfer | One near each of 0.3, 5, 20 and 80 Jupiter masses. |
| 16 | Null controls | No injected companion. Use an actual model of the instrumental and astrophysical noise. |

For each signal, the joint density in log10 mass and log10 radius is uniform within the named cell. `density_log10m_log10a` gives the conditional density per dex squared. Orientation is isotropic, both angles and the mean anomaly are uniform over a full circle, and e is uniform over [0, 0.85). This is a computational design. For population reweighting, use the mixture of overlapping cells weighted by their allocation probabilities and multiply by the other proposal densities. Never extrapolate outside the injection support. The 27-star sample and the public trial are intentionally sparse. Production simulations must include low masses below the working cut, radii outside the analysis, the high-eccentricity tail, extra companions and luminous stars.

`tools/trials.py` also includes `signal(row, jd_tdb, parallax_mas, psi_rad, light_fraction=0)`. It evaluates a single two-body reflex velocity and photocentre offset. Mean anomaly is defined at BJD_TDB 2457936.875. The node runs from north toward east. Periastron refers to the relative orbit. A positive radial velocity is receding. Offset and scan angle are in mas and radians. Use the first return value at RV epochs and the second at scan epochs. The deterministic check below uses a synthetic epoch for both.

```sh
cd tools
python3 -B - <<'PY'
from trials import ROOT, read, REFERENCE, signal
case = next(r for r in read(ROOT/'trial_inputs/truth.tsv') if r['cell'] != 'null')
print(case['case_id'], signal(case, REFERENCE, 25.0, 0.7))
PY
cd ..
```

Convert the Gaia times with an explicit, tested TCB to TDB transformation and check the RV source time convention before any real injection. The function does not supply a five-parameter astrometric model, perspective acceleration, spectral blending, correlated errors or a search. Its unit tests check its orbit convention independently using true anomaly. That agreement verifies the two-body calculation. Archive calibration still requires independent checks.

For each case, give the three searches identical underlying data wherever their channels overlap. Record the noise realization, background system and search configuration. Process 2,160 cases in RV alone, astrometry alone and the joint model, giving 6,480 first-pass searches before repeats. Include nulls on simulated blank data and known binaries. Injecting nothing into a genuine planetary system cannot establish a planet-free false-alarm rate.

Compute the paired change in the fraction of correctly assigned orbits, `mean[J − max(R,A)]`, where each indicator is one only for recovery of the same injected object. Also report recall relative to each single method, gain and loss counts separately and a star-block interval. Calibrate the union procedure as a whole to the same false-alarm probability as the joint pipeline. A channel's absence is missing data. A valid search with no accepted signal is a non-detection. Never substitute the 20% catalogue association tolerance for the 5% period-accuracy diagnostic.

## 5. Convert an orbit experiment to a population test

**Observing history.** Obtain a parent roster before inspecting an external programme's discovery outcomes. Record original cuts, late additions, reasons for dropping targets and whether an observation was triggered by earlier RVs, activity, imaging, Gaia or outside reports. If the entry mechanism is unknown, use those observations for orbit characterization only. Restrict any occurrence result to the defensible parent population and report the exclusions. Split by physical system and programme, including overlapping binary components. Do not count follow-up observations as a new survey.

**All-target route.** Use the likelihood in section 5 of the paper. A simple initial multiplicity model is a Poisson process conditional on a host-specific propensity, with the integral of the occurrence intensity giving the expected number. Integrate over propensity to allow more multi-planet systems. Test sensitivity to within-system correlations and dynamical spacing. Account for the ordering factor in priors on ordered orbits. If using separate orbital fits with different k, include their evidences. Check effective sample size after reweighting for every host and repeat with broader interim support when needed.

**Catalogue route.** If an independent programme supplies only search output, model the probability of all outputs including the null and false positives. For a test model with zero or one companion, let f denote the probability of one, b the probability of any false detection with no companion and S(θ) the probability of any accepted result given one orbit θ. The probability of no detection is `(1−f)(1−b) + f ∫[1−S(θ)] p(θ) dθ`. Use a marked response for nonempty outcomes including aliases. Verify that the empty and all nonempty outcomes sum to one. Generalize to whole systems for the actual analysis. Do not apply this response to the same system already represented by its full measurements.

**Model comparison.** Fit a mass-dependent broad trend and a common-period enhancement under the main null. The primary alternative adds one nonnegative Gaussian at the nominal predicted radius and fixed width. Compare predictive scores on the same held-out observations under each contender. For model h define `L(h) = sum over test systems of log p(data_i | training data, covariates_i, h)`, integrating over fitted hyperparameters and nuisance distributions. Fix any survey-specific calibration using independent calibration data or a predictive prior. Define the primary score gain as `L(added) − max L(competing nulls)`. Run the entire protocol in each simulated survey, including any adaptation of the null or scans across alternatives.

**Proposed thresholds.** Use the worst calibrated 95th percentile of the null score distributions and require an external gain above both zero and that threshold. For multiple formal alternatives calibrate their maximum score improvement. Use separate simulations to estimate the realized false-positive frequency. Start at 1,000 independent survey replicates per null family if computation permits, giving about 0.7 percentage point binomial standard error at a true 5% rate. Use further simulations for close decisions. Report Monte Carlo intervals. Do not interpret 462 overlapping sky partitions as 462 independent surveys.

**Separate power tests.** Include smooth, fixed-period, fixed-radius, broad turnover and contaminated populations. Under the alternatives, simulate peak factors of 1.5, 2 and 5 with widths 0.05, 0.075 and 0.10 dex. Simulate α = 0, 1/3 and 1 with matched reference normalization as well as the actual 1,400-day and 2.7-au predictions. Match total occurrence in one design and hold the background fixed in another. Count recovery of an excess separately from correct classification of its slope. Treat a near-zero amplitude or indistinguishable components as a failure to identify a slope. Report power conditional on stellar mass, true companion mass and eccentricity. The proposed target is 80% power at the agreed twofold benchmark for each claim being evaluated.

**Physical test.** Before opening external outcomes, choose a disk model grid independent of the catalogue peak. Record formation-age, accretion, stellar-luminosity and opacity distributions. For each star propagate the predicted distribution of log ice-line radius into the occurrence calculation. Compare with the same-width empirical feature and test whether extra radial scatter is constrained. Refit conditioning on q and metallicity. Check if mixtures of the Gilbert classes, luminous systems or long-period aliases explain a trend. A positive radial association is evidence about present orbits. Inferring a formation mechanism needs an additional model for subsequent dynamics.

## 6. What to return

Supply a short scientific note with a claim, its strongest competing explanation, the current limiting systematic and the result that would change the conclusion. Save one record for each unit below, plus a change log.

| Product | Minimum fields |
|---|---|
| Target ledger | Immutable system and component identifiers, input releases, selected status, cuts, missing channels, observations, triggered visits, stellar priors, calibration role, review outcome. |
| Orbit fits | System ID, channel set, assumed k, priors, evidence with error, mode and weight, sample file, residual checks, predictions, convergence, ambiguity, fit failure code. |
| Search results | Case ID, search mode and thresholds, host ID, reported orbit or trend, alias flags, activity checks, model weights and explicit empty or failed result. Keep truth in a separate keyed file. |
| Recovery | True and fitted mass and radius, object assignment, separate and joint decisions, relative period error, wrong companion, false positive, noise source, proposal, weight, effective support and host-block uncertainty. |
| Population | Reported domain, parent selection, held-out IDs, model equation and prior version, samples, predictive scores by system, calibrated thresholds, power, bounds, coverage and sensitivity to each assumption. |
| Follow-up | Target, competing posteriors, feasible dates, instrument, noise model, predicted RV intervals, expected change in membership or model uncertainty per observing hour. Keep a separate track for an unbiased cadence. |

The first twelve weeks are a planning horizon. If the survey model fails validation, return the benchmark discrepancies and an observing design. If the peak remains unidentifiable, publish the sensitivity and limits that the data support. Do not force a detection or a slope estimate to complete the schedule.
