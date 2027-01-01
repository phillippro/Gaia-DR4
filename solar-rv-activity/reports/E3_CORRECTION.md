# E3 follow-up: tail-job collection and admissibility audit (2026-09-26)

Scope: collect the six surviving N4v3_cals / N4v3_full Agatha runs, audit admissibility, and perform the referee-requested versioned target-scalar refit on HARPS-N and NEID. No retraining or simulator production. Read HANDOFF.md, BENCHMARK.md, E1_audit.md in order, then E3_labelfree.md, README_v3.md and both table annotations. This report supplements rather than overwrites the original E3 report. Summary and handoff remain referee-owned.

## State of the six surviving jobs

At 11:11 CST the six original R processes were still alive: n42 carried N4v3calsraw/rawT/injT (PIDs 1016986 / 1017016 / 1017042); n43 carried N4v3fullraw/rawT/injT (1701213 / 1701360 / 1701493). Each node load was approximately 3.0. Output directories existed but no final diagnostic CSV had yet been written. Individual `Finished!` lines refer to internal searches, not completion of the entire diagnosis. No duplicate jobs were started.

Remote root: `/home/ffeng/Documents/projects/dwarfs/data/combined_triage/sun`. Logs: `logs/N4v3{cals,full}{raw,rawT,injT}.log`; final products: `agatha/N4v3{cals,full}{raw,rawT,injT}/`.

The effective search upper period is **5376 d**, despite PMAX=2000: `agatha/run_sun_diag_multi.R` uses `max(1.5*tspan, PMAX)`. Results above 450 d must not be promoted to detections or vetoes by an n/3 flag. This collection does not change E1's significance calibration. A candidate from the one benchmark injection is not a multi-realisation recovery result.

## Admissibility findings requiring referee correction

1. **The calibrated simulator is solar-calibrated, not end-to-end label-free.** The network loss sees synthetic labels, but the synthetic training distribution was fitted using the observed solar RV minus DE430 truth. `n4v3_resp.py:21` loads `labels_truth.npz`; lines 98–109 regress the measured line response on those activity labels; `n4v3_calib.py:36–47` reads the resulting response tables as fit targets; `n4v3_iter.py:15–16` uses their slow/fast label RMS. README_v3.md:127–136 explicitly describes fitting the ingredient mixtures, filling factors and RV/index scale to those targets. Thus real labels influence learned weights indirectly through simulator parameters. Call these **simulation-trained networks with solar-label-calibrated physics**. Their application on another instrument can be zero-shot relative to that instrument, but NEID observes the same Sun, not an unseen star. This does not invalidate the measured RV output; it invalidates the unrestricted training-regime-U and independent solar-test claims. An independent solar holdout would need to exclude it from simulator calibration as well as network fitting.

2. **The published injected series freezes RV-fitted scalars.** In `n4v3_post.py:40–50`, `_s` is fitted on inj0 observed daily RV and applied unchanged to both `P` and `P1`. In lines 95–111, combination coefficients `c` likewise come from inj0 and are reused for inj1. Consequently the cals/combo near-unity preserved fractions test a fixed correction, not the complete fitted procedure required by BENCHMARK pitfall 3. Refitting the scalar or combination can absorb chance projections of a planet onto the shape-prediction columns even if those columns are Doppler-invariant. The statements “any rescaling or combination cannot absorb a planet” and “keep stays 1 by construction” are mathematically too strong for an RV-fitted correction. Freeze simulator/model calibration only if it is declared an external training stage; independently rerun every target-data fit on injected target data. Until that is done, cals/combo injection recoveries are provisional frozen-fit diagnostics.

3. **The two protecting sinusoids have fixed periods, not freely searched periods.** `n4v3_post.py:43` and `:99` hard-code 398.9 and 378.1 d; amplitudes/phases are free. This matches the known solar giant-planet periods, rather than an uninformative search across 365–400 d. It needs an explicit referee ruling against the contract's blind/no-per-planet-tuning requirement. Report the actual fixed frequencies, not “two free 365–400 d sinusoids.” The full variant (zero post-fit scalars) is unaffected by the scalar-refit defect, while retaining the solar-calibrated simulator limitation.

The referee subsequently authorized the small target-scalar repair documented below. It does not repair the solar-label simulator calibration or turn this into an independent solar validation.

## Superseded statements still present on disk

These are exact local locations before leading correction notices were inserted on 2026-09-26 in E3_labelfree.md and README_v3.md (their historical bodies remain intact; body line numbers in those two files now shift by three). Other historical files were left intact.

| File and line | Obsolete or overstated claim | Required reading |
|---|---|---|
| `methods/N4_common/README_v2.md:25` | +0.11 m/s per m/s differential shift | Historical 3-yr estimate only; decade is +0.286 +/- 0.005. |
| `methods/N4_common/README_v2.md:63`, `:69`, `:165` | p=0 / all lines shifted alike / no depth law | Historical v2 calibration; decade-calibrated exponent p=1.6 and clear depth-dependent response. |
| `methods/N4_common/README_v2.md:128`, `:170` | half-rotation underpredicted 3x as missing mechanism | Superseded anchor: rotational peak 26.3–26.5 d; measured K(13.4)/K(26.8)=0.79–1.23. |
| `methods/N4_common/README_v3.md:106` | Repeats 3x claim as rationale | Internally superseded by its own section 6.4 at line 275. |
| `E3_labelfree.md:22`; `methods/N4_common/README_v3.md:157`, `:332` | Nothing to hold out / no validation needed | Solar data calibrated simulator; fitted target scalars also need validation. |
| `methods/N4_common/README_v3.md:163`; `methods/N4v3_cals/README.md:20` | Guaranteed planet safety under arbitrary rescaling | Only a fixed scalar has this invariance; RV-fitted scalar must be refit under injection. |

The v2 numbers should remain as historical measurements only with an explicit superseded annotation. Their replacement numbers are already recorded in E3_labelfree.md:44–49 and README_v3.md sections 1 and 6.4. The summary/agatha tables do not themselves encode these physics numbers. Neither table's old n/3 flags override E1's above-450-d restriction.

## Completed tail collection

All six original jobs finished with rc=0 and their CSV/Robj/PDF products and logs have been collected locally. Last completion was N4v3fullraw at 11:28 CST; n43 was idle at the 11:42 recheck. Outputs remain under `agatha/<tag>/`, logs under `logs/<tag>.log`. These are **historical pipelines**, not Agatha tests of the new scalar-refit outputs. No Agatha jobs were relaunched.

| Historical variant | Giant blend, period and lnBF W/MA/AR | Control | Injected-series output |
|---|---|---|---|
| N4v3_cals | 395.19 d; 3405.9 / 303.2 / 19.0 | Solar half-rotation 13.768 and 14.306 d; long residuals 492.93 and 3353.1 d | 25.325 d: 31.1 / 18.9 / 9.6; 87 and 224.7 d absent among four returned signals |
| N4v3_full | 394.76 d; 2930.2 / 249.5 / 54.2 | Half-rotation 13.776 d; long residuals 473.14, 834.55, 3375.7 d | 227.88 d: W 21.2, MA/AR absent; 25.3 and 87 d absent among four returned signals |

These are lnBF at the **fitted search peaks**, not new fixed-period likelihood calculations. No multi-realisation claim follows. Both controls have only solar-class or >450-d returned features; none of the latter is interpreted by noise-model voting. The cals short-period recovery remains a frozen-scalar-pipeline result; its near-unit corrected keep below does not substitute for rerunning Agatha on the refitted series. Full is weaker and does not recover the 87-d benchmark injection in the returned list. Its raw series also has a 438.85-d secondary feature (252.8/95.3/18.4), and cals a 362.52-d feature (149.4/29.6/55.3); do not silently count raw blend neighbours as additional planets.

## Target-scalar injection repair: versioned outputs

Scripts `E3_code/e3_refit.py`, `e3_refit_neid.py` and `e3_compare.py` used existing exposure predictions on n42; full referee evaluations ran on n42/n43 with nice=10 and four BLAS/OpenMP threads. Four new method directories, each containing both contract files, README, metrics and evaluation figure:

- `methods/N4v3_cals_refit20260926/`
- `methods/N4v3_combo_refit20260926/`
- `methods/N4v3_cals_neid_refit20260926/`
- `methods/N4v3_combo_neid_refit20260926/`

The identical fixed 398.9/378.1-d sine/cosine design and daily binning are retained. The coefficients are fitted independently to each injected/uninjected observed daily RV. NEID per-era prediction centering follows the original implementation; its documented heliocentric-to-barycentric restoration remains separate from coefficient fitting. These are **solar-period-informed reference rows with solar-calibrated simulator physics**. No simulator parameter is recalibrated and no network retrained.

| Series | N | Old frozen-fit keep at 25.3 / 87 / 224.7 d | Refit keep | RMS change to injected RV versus frozen fit (m/s) |
|---|---:|---|---|---:|
| HARPS-N cals | 1856 | 0.98987 / 0.99002 / 0.98934 | 0.98997 / 0.99123 / 0.98473 | 0.00525 |
| HARPS-N combo | 1856 | 0.99374 / 0.99328 / 0.99510 | 0.97887 / 0.98524 / 1.00337 | 0.04799 |
| NEID cals | 1019 | 0.99327 / 0.99481 / 0.99453 | 0.98923 / 0.99027 / 1.00501 | 0.02055 |
| NEID combo | 1019 | 0.97652 / 0.97745 / 0.97655 | 0.96407 / 0.96951 / 0.98407 | 0.04025 |

The effect is modest for this one injection but is not zero: the largest loss is NEID combo at 25.3 d, keep=0.9641. This confirms that Doppler-invariant input does not guarantee invariance of RV-fitted coefficients. The published “flat to 0.3% / structurally no absorption” claim must be retired. It does **not** establish an unknown-planet detection rate or solve the independent-validation issue.

| Refit row | Control residual 1/10/100 d (m/s) | Valid P30 limit (m/s) | P300 limit | Injected red-noise SNR 25.3/87/224.7 d |
|---|---|---:|---|---|
| cals | 1.350/0.875/0.611 | 0.304 | 0.331 | 6.87/3.49/4.02 |
| combo | 1.155/0.726/0.409 | 0.289 | 0.304 | 8.01/3.81/3.32 |
| cals_neid | 2.476/1.862/1.268 | 0.854 | invalid: beyond span/8 | 1.35/1.14/1.10 |
| combo_neid | 1.937/1.415/0.779 | 0.572 | invalid: beyond span/8 | 3.02/1.76/2.05 |

For HARPS-N cals the control times/RVs/errors are bit-identical to the historical contract file. Solar combo differs by at most 0.0004 m/s in RV and 0.0001 m/s in uncertainty from floating-point operation order. Each new injected and control file has exactly matched times. Control-based limits therefore do not materially change; the repaired measurement is injection preservation. The NEID span is approximately 5.6 yr, so 300 d also exceeds span/8 and is not a valid analytic limit. NEID evaluations used the referee's updated evaluator that masks it.

Coefficient order and exact values are preserved in `E3_code/refit_coefficients.json` and `neid_refit_coefficients.json`. Rounded values:

| Target / row (column order) | Control coefficients | Injected coefficients |
|---|---|---|
| HARPS-N cals (cal) | 1.609820 | 1.613027 |
| HARPS-N combo (aug, cal, calnc, full, fullidx) | 0.693131, 3.932238, -2.113466, -2.986233, 1.053264 | 0.651111, 3.948358, -1.985898, -3.067913, 1.090462 |
| NEID cals (cal) | 0.850859 | 0.827731 |
| NEID combo (aug, cal, calnc, full) | -1.946233, 1.754583, 1.136071, 0.587111 | -1.945069, 1.821805, 1.150619, 0.479980 |

Solar combo has five columns (including fullidx); the actual NEID combo has four because no NEID fullidx cache was present. The historical “five scalars on NEID” wording overcounts by one.
