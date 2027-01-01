# A7: spectral preservation and view-disagreement regularization

## Referee decision

The A6 direct shape model retains its development-set scatter improvement, but **fails the registered full-refit signal-preservation gate**. Neither registered family advances to TEST. All 89 TEST and 11 embargo nights remain scientifically unread in A7. This is a supervised-readout limitation, not evidence that useful spectral activity information is absent.

Three agents completed data/basis, model, and independent-audit tracks on astro compute nodes. The experiment uses 193 FIT and 39 VAL nights, the same 410 lines and 16 coadded derivative features. Previously completed CONTROL states and spectral-injection caches were reused. There was no new neural training, raw-spectrum download, or reduction campaign. Full branch refitting here means the registered downstream adaptive feature/readout recipe; the A4 covariance factor remains externally frozen, and upstream intervention products are inherited.

Independent replay reproduces the scientific failure. Its first augmented-intercept solve matches coefficients, delivered RVs and signed gains below 1e−13, but pointwise NLL differences reach 5.40e−13 and fail the literal numerical gate. That source, manifest and failure are retained. A separately prebound centered/Cholesky arithmetic check leaves all producer states, science rules and tolerances unchanged; its final status is recorded below. No scientific gate depends on relaxing a numerical tolerance.

## Development scatter and regularization

| CONTROL metric (m/s) | Raw | A6 direct / selected A7 family |
|---|---:|---:|
| FIT nightly scatter | 2.348808 | 1.924102 |
| VAL nightly scatter | 1.561252 | 1.224079 |
| VAL RMS about FIT mean | 1.595130 | 1.244837 |
| FIT A−B RMS | 1.484454 | 1.678337 |
| VAL A−B RMS | 1.589424 | 1.759296 |

The nine-penalty baseline and 54-pair view-disagreement family both select `(lambda1, lambda2) = (100, 0)` on CONTROL VAL prediction NLL, before injection scores are opened. Thus the expanded family supplies no improvement on CONTROL and does not repair the A−B inflation under the registered selection rule. No alternative penalty is promoted retrospectively by scatter, view consistency, or injected gain.

The penalty uses the uncentered FIT shape-difference second moment, `S_delta = sum (x_A-x_B)(x_A-x_B)^T / N_FIT`, in the existing standardized coordinates. This is a Tikhonov penalty on view disagreement, not a demonstrated errors-in-variables deattenuation or an isolated photon-noise covariance.

The exact VAL A−B variance identity is

`Var(D−E)−Var(D) = 0.303681533 − 2(−0.171854821) = 0.647391175 (m/s)^2`,

where D is the raw target-view difference and E is the actual opposite-view predicted correction difference. The uncentered mean-square increase is `0.308443296 − 2(−0.130205299) = 0.568853894 (m/s)^2`. The negative cross-covariance contributes materially; independent photon noise alone is not an established explanation. Feature noise, view evolution and instrumental effects are not physically separated here.

## Paired K = 0.20 m/s preservation

Signed gains use exact CONTROL-exposure-weighted sine/cosine phase columns and CONTROL nightly view masses. Gates require sine gain in [0.9, 1.1] and absolute quadrature at most 0.1 at **both** periods. These are conditional response tests, not period searches or detection significance.

| Recipe / attribution route | 25.3 d VAL sine | VAL quadrature | 87 d VAL sine | VAL quadrature |
|---|---:|---:|---:|---:|
| Raw, branch line weights | 0.999815 | +0.000007 | 0.999880 | +0.000035 |
| Frozen CONTROL readout | 1.000316 | +0.000024 | 1.000562 | −0.000249 |
| Baseline full branch refit, VAL reselection | **0.868064** | +0.067716 | 1.017209 | −0.017961 |
| Baseline true target-only refit | **0.867798** | +0.067314 | 1.016642 | −0.017634 |
| Disagreement family full refit, VAL reselection | **0.868064** | +0.067716 | 0.909350 | −0.011196 |
| Disagreement family true target-only refit, VAL reselection | **0.867798** | +0.067314 | 0.908840 | −0.010888 |

Both families fail 25.3 d: the sine coefficient is attenuated by about 13.2%, although the quadrature passes. The baseline retains `(100,0)` on both injected branches. The expanded family selects `(100,100)` on the 87 d branch; holding the CONTROL numeric penalty instead returns the baseline response. Its 87 d selection changes the gain substantially without fixing the 25.3 d failure. Every registered route, including failures and fixed-penalty comparisons, is retained in `scoring_out/comparison.json`.

FIT full-refit baseline gains are 0.920806 at 25.3 d and 0.950465 at 87 d. In particular, 25.3 d has a worse gain on VAL than FIT: out-of-sample prediction does not itself guarantee preservation of a coherent orbital signal.

## What causes the distortion

Frozen readout gains remain close to unity. True target-only refits hold CONTROL shapes, normalization, precision, pooling and penalty definition fixed and change only the measured RV targets. They reproduce nearly all the full-refit response: the baseline VAL full-minus-target-only sine differences are about 0.000266 and 0.000567 at 25.3 and 87 d. These comparisons identify supervised target dependence as the dominant measured pathway in this bounded experiment.

The frozen-head comparison includes branch-specific upstream template, derivative-basis and weighting changes. It is not a completely frozen extraction or an isolated interpolation test. All 410 bin assignments remain unchanged, but feature values and weights have small branch responses; those diagnostics are retained rather than declared exactly invariant.

The analytic fixed-design response operator also corrects the interpretation of the earlier random-night experiment. Its FIT trace leverage is 9.752083 and its expected centered response gain for independent Gaussian night labels is 0.949208. The previous single realization's gain 0.889442 is not the expectation or a universal 11% attenuation rate. Neither random-label result predicts preservation of arbitrary periodic signals.

## Data boundary, reproducibility and limits

Only 1,824 paired-cohort exposures (1,526 FIT and 298 VAL) were materialized. Inherited static FIT templates use 199 FIT nights / 1,538 FIT exposures, including six short FIT nights omitted from paired temporal fitting. This FIT-only static footprint is disclosed, not counted as extra temporal training nights. No mixed scientific array was deserialized wholesale: selected rows were sought directly from stored NPY members; whole-file SHA256 checks are opaque byte integrity operations.

Pre-execution sources and inputs were frozen separately for staging, basis construction, CONTROL selection, injected fits, scoring, and independent replay. Four numerical threads and compute-node-only execution were used. The independent access audit verifies selected-row identity, disjoint views, exact native RV replay and paired phase construction. Independent spline/QR basis reconstruction has its separately declared inherited 1e−8 tolerance; it is not represented as 1e−13 feature identity. New model coefficients, NLL, delivered RVs and phase scores are subject to the literal strict 1e−13 replay gate.

The 39 VAL nights span less than one 87 d orbit. Two periods and one phase per period cannot establish a general detection threshold. The data are an eight-order NEID solar development experiment, not a revision of the historical full HARPS-N N3a benchmark or a tau Ceti transfer result. Lower RV scatter is neither unique stellar-activity identification nor proof of recovery at 0.20 m/s.

## Final numerical audit

The bounded centered/Cholesky v2 replay **fails** the unchanged strict gate; maximum recorded discrepancy is 1.70530257e-13. Final marker `MODEL_V2_AUDIT_FAILED.json` has SHA256 `85bf9570b75f61643194bb9a49db4cac7045886ed4e69b342c7bf19664983b2e`. The augmented v1 NLL failure is preserved. Both scientific preservation gates fail independently of this numerical status. No TEST extraction or evaluation ran.

## Next bounded step

Keep TEST sealed. `FOLLOWUP_DESIGN.md` specifies an inactive blocked out-of-fold and joint orbital/activity comparison on FIT/VAL. Out-of-fold fitting tests sensitivity to reusing targets but cannot guarantee periodic preservation. Keeping full-FIT models for VAL means that changing only the FIT predictions to out-of-fold predictions cannot repair the failed VAL gate. A joint estimator must model the orbital and activity bases together in observation space, propagate their covariance and report degeneracy; fitting known injected frequencies is not a blind planet-safe RV cleaner. No completed A6/A7 fits should be repeated and no TEST-based penalty, bin, feature or period tuning is authorized by this failed gate.

## Evidence

- `EXECUTION.md`: prospective protocol and exact conditional TEST rule.
- `DATA.md`, `DATA_READY.json` under `data_out/`: staging and branch-specific basis provenance.
- `MODEL_RESULTS.md`, `model_out/`, `scoring_out/`: candidates, selected states, all attribution routes and score artifacts.
- `AUDIT.md`, `audit_out/`: independent access, basis, fixture and final numerical replay evidence.
- `A7_TEST_ADMISSION.json`: root decision; a failed record grants no TEST access.
- `REFEREE_INTEGRITY.json`: final administrative source/result hash closure, after reports are finalized.
