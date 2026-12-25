# HAT-P-7 postdoctoral research guide

## 01  Start with the scientific question

**Does a distant star leave more close, misaligned planets, or does it mainly remove the planets it excites?** The present evidence supports increased early loss. Your first job is to test whether that finding survives a better definition of the starting population and a more physical treatment of close passages.

[Working manuscript](paper/output/pdf/HAT-P-7-draft.pdf) · [Editable source](paper/manuscript.tex) · [Technical note](direct/output/pdf/HAT-P-7-direct.pdf) · [Guide PDF](paper/output/pdf/HAT-P-7-postdoc.pdf)

### What we know at 2 Myr

A is the host, b the planet, c the intermediate companion and B the wide star. Each entry below counts planets **without B / with B**, out of 96 on each side. The two samples use the same exploratory orbit library. Both include post-entry follow-up only when two validated resolutions agree.

| Sample | Independent draws | First entry | Present at 2 Myr | Lost | Escaped |
| --- | --- | --- | --- | --- | --- |
| Baseline | 24 with four phases | 2 / 2 | 2 / 1 | 32 / 58 | 16 / 23 |
| New sample | 96 with one phase | 0 / 3 | 0 / 1 | 39 / 69 | 24 / 45 |

The baseline change in loss is +27.08 percentage points. The new sample gives +31.25 points. Among 50 new pairs passing the initial stability screen, the change is from 0 to 28 losses, including 12 escapes. Test that subgroup on an independent, predeclared sample. A high loss rate without B limits the possible increase in the other subgroup.

**Why survival remains open.** The main endpoint was occupancy at a fixed age. The change has opposite signs in the two samples. All 12 occupants across the five settings are prograde and below 68° in true obliquity. A single retrograde entry is sensitive to numerical precision. None matches the observed period and tilt at 2 Myr.

### What to deliver first

- **First two days.** Rebuild the tables from a clean checkout. Return the commit, environment, logs, any discrepancies and one independently reconstructed figure. Start with [the paired records](direct/results/pairs_2myr.tsv).
- **First week.** Send the project lead an input inventory, one comparison to the published dynamical setup, and a proposed protocol with a cost estimate. Separate what can proceed using public inputs from what needs data access.
- **Next decision.** Choose a conditional dynamics paper or a system-specific paper using the tests on pages 4–6. The schedule is a suggested order of work. Do the numerical audit while waiting for any missing data.

> Treat the current draft as material for scientific review. No authorship, journal submission or further computing allocation is assumed.

## 02  Reproduce the numbers

Start with a clean copy. Record the commit printed by `git rev-parse HEAD`. The first two Python checks use only Python 3.9 or later with assertions enabled. No cluster, spectra or posterior file is needed.

```bash
git clone --filter=blob:none --sparse https://github.com/phillippro/Gaia-DR4.git
cd Gaia-DR4
git sparse-checkout set hat-p-7
git rev-parse HEAD
cd hat-p-7
python3 paper/analysis/products.py
python3 -m unittest discover -s paper/analysis -q
```

Expect **480 matched pairs** in five settings and **12 passing tests** in this revision. The first command compares generated content and source hashes in memory. Avoid `--write` when auditing. A portable handoff archive can start in `hat-p-7/` at the first Python command.

### Independent reconstruction

Use a fresh Python 3.9–3.11 environment for these NumPy and pandas pins. Record any platform substitutions. Start in `hat-p-7/` and choose an unused output directory for each rebuild.

```bash
python3 -m venv paper/work/venv
. paper/work/venv/bin/activate
python -m pip install numpy==1.24.4 pandas==2.3.3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd direct
python -m unittest -q
python rebuild.py --out work/postdoc-01
python slurm/account.py
cd ..
```

Expect 71 direct tests, table agreement, 960 audited branches, 36 overlap passes, 19 guarded returns and no iteration-limit warnings. The offline accounting total is 297.772778 core-hours across 1,396 completed tasks. Public run labels are anonymized and cannot query the scheduler.

### Optional native audit

See [the reproduction guide](direct/REPRODUCE.md) for state and compiler dependencies. Run `python3 sources.py` then `python3 check_native.py` inside `direct/` for force, restart and guard tests. Run `sh paper/check_force.sh` from `hat-p-7/` with those sources present to check six circular rates. The first source retrieval may need network access.

> If a check fails, preserve the output, command and environment. Identify the first mismatching key and unit in the [discrepancy log](paper/followup/discrepancies.tsv). Keep the archived tables unchanged.

## 03  Audit the comparison

Use [the protocol](direct/protocol.md) for the original question and [the data dictionary](direct/DATA.md) for event meanings. The historical `HAT-P-7_Postdoc_EN_192/` directory is a different experiment. Reused branch numbers do not identify reused orbits.

### Keep the correct unit of analysis

Join by `group, id, phase` for a pair or `group, j` for a trajectory. Include `age` for repeated observations and `resolution` for continuations. Even j omits B. Odd j adds B. For the baseline, j = 8(id − 50) + 2 phase + B. For new draws, j = 2(id − 1000) + B. Check the source index and inner relative states before taking differences.

| Record | Independent check |
| --- | --- |
| [Starting vectors](direct/inputs/states.txt) and [new vectors](direct/inputs/rep_states.txt) | Subtract the barycenter shift. Match the inner coordinates and velocities. |
| [Primary bounds](direct/results/contrasts.tsv) | At 2 Myr assign all open cases both ways. Baseline occupancy spans −2.08 to +2.08 points. |
| [Combined outcomes](direct/results/agreement_outcomes.tsv) | Retain direct events. Use an extension only after both resolutions agree. |
| [Paired records](direct/results/pairs_2myr.tsv) | Rebuild the four loss cells. Baseline counts are 30 both, 28 only with B, 2 only without B and 36 neither. |
| [First entrants](direct/results/survivors.tsv) | Count 18 entries and 12 occupants across settings. Check the simultaneous periods and angles. |

The hot Jupiter criterion requires b to be bound to A with 0 < a < 0.1 au and e < 0.1. The comparison angle is between the host spin vector and b's orbital angular momentum. Use the sky-projected angle only when explicitly projecting the simulated orbit.

### Three traps to catch

- Resample the 24 draws as blocks, each with all four phases. Keep the numerical and physical variants separate. In the independent sample the single discordant survivor gives a conservative interval of −4.45 to +6.46 points. Zero events in one direction do not exclude that direction.
- Distinguish entry from occupancy and an excursion past 100 au from escape. Recreate the order of events for c initially outside 10 au. Among the 52 baseline systems with B, 28 cross, 24 follow the ordered sequence and all 24 are lost.
- Compare [the saved-state restart](direct/host.md) to [the time-zero experiment](direct/from_start.md). At lower stellar dissipation branch 125 survives from the saved state. The weaker tide applied from the start yields no capture in that pair.

> Return one independent paired loss table and a plot of matched outcomes. Explain the exact versus Monte Carlo subgroup percentile using [the analysis notes](paper/README.md).

## 04  Establish the observational inputs

The dynamical audit can proceed without the pilot likelihood. Before inferring the observed system's orbit or a migration probability, inventory the data with [the provenance template](paper/followup/observations.tsv). Preserve originals privately, record permissions and checksums, and keep identifiers as strings.

The [pilot input manifest](recheck/results/imaging.json) lists 16 files for the optional local replay. The full KPF resample and raw spectra are absent from this public checkout. If supplied with permission, verify them against the recorded hashes before rerunning any inference.

### Radial velocities and transit times

Begin with [the KPF extraction notes](HAT-P-7c_KPF/START.md) and [the orbit notes](HAT-P-7c_KPF/NOTES.md). Obtain the original RV and transit-time tables from the project lead or authorized archives. Request machine-readable HIRES epochs from the authors if needed. Track overlaps with the 13 figure-derived epochs. Keep digitizations in a separate sensitivity run. Never count the same exposure twice.

Treat the July 2025 engineering exposures as a single night. Check KPF wavelength calibration, templates, arms, detector drift, barycentric correction and nightly systematics. Fit without KPF first, then add only validated velocities with an instrument offset and jitter. Document time origins, exposure midpoints, RV signs and transit cycle counts. Compare the original and independently fitted ephemerides.

### Astrometry and imaging

Verify Gaia source `2129256395211984000`, position, product version and row selection against the official archive with [the retrieval notes](HAT-P-7c_DR4/README.md). The pilot reports 87 rows. Audit scan-angle signs, reference epoch, TCB and TDB, visit covariance, outliers, parallax and companion light. Fit the photocenter. Avoid reusing a catalog solution as an independent prior on the same epochs.

For the [masking replay](recheck/README.md), five of six held-out controls exceed the target's 1.04% peak. Retrieve the original frames, orientations and calibrators before changing any weights. Freeze a blind search region, calibrator exclusions and covariance model. Measure completeness and false positives by injection and recovery over the same search area. If this fails, omit imaging weights and state why.

### Decision for the paper

Compare leave-one-instrument-out fits, alternative jitter and visit models, companion-light assumptions, and posterior predictive residuals. Report changes in c's mass, pericenter, orientation and the predicted light travel time. Keep a public, simulation-only route available if the fit cannot be independently validated.

> Return a provenance manifest, residual panels, sensitivity table and a release decision for every input. The public repository should contain only authorized data.

## 05  Design the next dynamical experiment

Read [Yang, Su & Winn (2025)](https://doi.org/10.3847/1538-4357/add5f7) and [Yang & Su (2026)](https://doi.org/10.3847/1538-4357/ae201b). The proposed contribution is an incremental effect of adding B to the same inner system. Reproducing an eccentricity cascade alone would repeat established work.

### First compare like with like

Start with a small local reproduction of the published fiducial architecture. Use A at 1.35 solar masses and c at 0.21 solar masses, 28 au and eccentricity 0.5. Use b at 3 au with 10° mutual inclination to c. Recheck the original force, lag, angular and termination conventions in the paper. Compare identical inner states with and without B. A high-inclination three-body run answers a separate question.

Then change one factor at a time. Compare the fiducial case, a physically justified distribution before migration and a validated orbit library if available. Model the wide orbit consistent with projection and document node and inclination priors. Include an isotropic control. Run the no-c and point-mass controls. Check whether the 12 clear escapes in the passing sample persist across these choices.

### Freeze the design before production

- Copy [the protocol template](paper/followup/protocol-template.md). Fix the primary endpoint, age, useful effect size, desired precision, seeds and analysis units in advance. A practical new target is the loss contrast in an independently defined, initially viable population. Keep hot Jupiter occupancy and true tilt as separate outcomes.
- Run [precision.py](paper/followup/precision.py) to explore scale. At pilot discordance rates a five-point half-width suggests 427 independent pairs. If zero events occur, 299 independent draws give a one-sided 95% upper bound below 1%. Recalculate for your population.
- Budget for fast losses, intact systems and expensive captures. Compare 2 and 10 Myr before longer horizons. A comparison to 400 Myr requires demonstrated coverage. Predefine censoring, archive cadence and missing-outcome bounds.
- Vary the disruption multiple, partial stripping, lag conversion, planetary radius and stellar evolution. Use direct integrations from time zero to test formation. From a saved state test survival only. Validate a fast continuation against IAS15 in every new regime. Check convergence of ensemble frequencies as well as individual trajectories.

> Return the frozen design, a precision and cost table, and pass/fail criteria. The previous 300 core-hour allocation covered the completed campaign. Obtain a new budget before any further paid run. Keep scheduler details and hostnames private.

## 06  Test the tide and decide what to publish

At the observed period, a circular polar model gives −3.71 versus −0.37 ms per year for two stellar lags. The equivalent acceleration difference is 5.26 m/s per year. A free constant line-of-sight acceleration produces the same quadratic timing term. The signs assume a positive receding velocity.

### Check whether existing observations can help

From `hat-p-7/` run the first command for a synthetic example. For the second, supply a private tab-separated schedule with `bjd_tdb` and `sigma_s` columns and replace the illustrative acceleration uncertainty of 1 m/s per year. Use independent timing errors only for this initial estimate.

```bash
python3 paper/followup/cadence.py
python3 paper/followup/cadence.py schedule.tsv --accel-error 1
```

The script projects out a fitted epoch and period. Eleven annual 5 s timings give just 1.62 standard deviations of separation even with exact acceleration. This is an illustration. Fit the full reflex displacement divided by the speed of light, its RV derivative, instrument offsets, jitter, timing covariance and an intrinsic period drift together. Check dynamical timing terms. Inject both lags and zero drift at the real cadence, blind the labels, and report bias, interval coverage and false detections.

### Choose a defensible conclusion

- **Dynamics.** If extra losses persist in a predeclared population, report the matched effect with its time dependence, uncertainty and competing outcomes. If it disappears, identify which input assumption controlled the result.
- **System-specific extension.** Add a measured orbit or decay constraint only after the observational checks on page 4. A null recovery can justify a sensitivity limit. The illustrative decay times are conditional model calculations.
- **Before submission.** Revise the [editable paper](paper/README.md). Verify each citation and numerical claim. Agree on author list, contributions, funding, instrument credits, data rights and [AI disclosure](https://journals.aas.org/author-llm-guidelines/). Have another scientist reproduce the results from an immutable release. Archive the approved evidence and cite its persistent identifier.

For the next revision, work on a topic branch and keep newly derived results separate. Regenerate the manuscript and guide with [the build script](paper/build.sh). Include changed assumptions, test logs and a new-versus-old table with the review request.

> Return a one-page recommendation, tracked manuscript edits, a reproducibility log and a list of remaining uncertainties. The project lead and coauthors decide whether the evidence supports submission.
