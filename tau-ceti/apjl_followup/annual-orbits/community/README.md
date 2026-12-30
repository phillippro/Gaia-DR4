# Testing an along-scan offset in an orbit search

**[Download the offline starter kit](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip)** · [Quickstart instructions](Quickstart.md) · [Read Section 7.1 of the Letter](../output/pdf/Letter.pdf) · [Prepare your visits](#prepare-another-target)

Run `python3 community/quickstart.py` in the unpacked folder with Python and NumPy for the 59 measured visits of τ Ceti. Add `--demo-dir example` to write a simulated two-gate example in a new folder. The ZIP contains both examples and `gaia_al.py`. The commands below that use other scripts or catalog tables require the [full analysis directory](../README.md#reproduce-locally).

For real targets, compare the no-orbit and orbit fits with identical nuisance terms. Apply an external calibration only when its predictive scatter has been validated independently. Keep the off-diagonal covariance in both fits.

## Start with one star

```bash
python3 community/worked_example.py
python3 community/gaia_al.py --period 385.2 --fixed 48 60 311 --axis-uas 590
python3 community/gaia_al.py --period 385.2 --fixed 48 60 311 --axis-uas 590 --rho 0.5
python3 community/published.py 553480551264062848
```

The first three commands use the 59 Gaia visits of τ Ceti and the K26 orbit. The last reads the supplementary catalog orbit of HD 33564. Replace that identifier with an exact `source_id` from `uniform/results/orbits.tsv` to test any retained population orbit. Preserve Gaia IDs as decimal strings. Rounding them to floating point can change the star.

The two programs fit different normalizations of the same physical quantity.

- `gaia_al.py --fixed` uses a unit semimajor axis. The fitted coefficient is a signed semimajor axis in μas. The optional `--axis-uas` converts the equivalent offset to the specified scale. It leaves the fitted coefficient in μas.
- `published.py` and `worked_example.py` multiply the complete published track by a dimensionless coefficient \(s\). For a fixed shape, \(s=1\) gives the published amplitude. `published.py --offset -50` tests subtracting a signed constant of −50 μas. Without `--offset` it tests the median in the star’s magnitude bin, even when the median is consistent with zero. The output describes a sensitivity test. It does not recommend an adjustment to the data.

For τ Ceti, \(C_W=0.7593\) and a free intercept absorbs 57.7% of the residual **template power**. The measured-data fit gives \(s=0.875\) with five sky terms and \(s=0.765\) with an additional intercept. Subtracting a fixed −88.3 μas gives \(s=0.586\). These are three distinct fits. The latter assumes a perfectly known offset for illustration.

## Interpret the overlap

Use the same visits, coefficients, estimated errors and nuisance columns for all comparisons. With \(LL^\mathsf T=\Sigma\), whiten the sky design, orbit, negative unit shift and measured series by solving systems with \(L\). Then project out the whitened sky design. Call the two residual templates \(r\) and \(d\). In these whitened coordinates

\[
C_W=\frac{r^\mathsf T d}{\lVert r\rVert\lVert d\rVert},
\qquad
\Delta s=b\frac{r^\mathsf T d}{r^\mathsf T r}.
\]

Here \(b\) is the **signed** offset being subtracted from the measurements. A positive cosine points toward a negative offset. A half turn on the sky changes that sign. Do not remove the residual means. The five sky columns constrain two positions, two proper motions and parallax. They generally leave the constant along the scan unconstrained.

```python
from community.gaia_al import weighted_cosine

# X is the sky design, o is the complete orbit in μas, Sigma is in μas².
result = weighted_cosine(X, o, covariance=Sigma)
lost_power = result["common_power_loss"]
sensitivity = result["scale_change_per_unit_subtracted"]  # change in s per μas
```

For diagonal errors pass `sigma=standard_deviations` in μas. Supply only one noise model. Both operations above use a fixed covariance. A new jitter fit can change the metric. The code verifies the power fraction with two direct fits to the template. It checks for zero norms and deficient rank. For a fixed amplitude parameter in a linear Gaussian model the remaining information fraction is \(1-C_W^2\). This identity does not describe a full search over nonlinear orbital elements, the probability of an artifact, or the fraction of observed variance explained by an orbit.

### Keep the three offsets distinct

In the whitened coordinates the best signed constant representing the **orbit** alone is
\(b_{\rm eq}=-r^\mathsf T d/(d^\mathsf T d)\). This is `equivalent_offset_uas` in the published-orbit tool. It is a geometric summary of the nominal orbit. A constant fitted to the **observations** with the sky terms alone can absorb real motion. A constant fitted to the observations **together with** the orbit competes with that motion. The fitted constants for the latter two cases appear under `M1` and `M4` in `zero_terms_uas`.

For τ Ceti those three numbers are −175.9, −168.2 and −33.7 μas, respectively. The external comparison median of −88.3 μas comes from 188 other stars. These quantities answer different questions. The best geometric match has the identity \(\Delta s(b_{\rm eq})=-C_W^2\) if that precise constant is subtracted. A predicted correction for a new star need not equal this value. For any independently chosen constant the scale response is given by Equation 3.

## Allow uncertainty in a predicted AL constant

For one common offset, `constrained_offset` accepts a finite mean and a nonnegative predictive standard deviation. It fits a fixed orbital track and reports the scale, model-conditional error and fractional information loss in Equation 4. It checks that the loss obtained by changing the covariance agrees with the projection formula. Use either `sigma=` for diagonal measurement errors or `covariance=` for the full measurement covariance.

This runnable example reproduces the region-specific calculation in Section 5 from the included data. Run at the revision root. The bin 3–4 is appropriate to τ Ceti. Replace the bin, source, track and noise model together for other observations.

```python
import math
import numpy as np
from community.gaia_al import (rows, load_visits, projected_track,
                               orbital_terms, constrained_offset, six_models)
visits = load_visits(rows("uniform/results/tau_visits.tsv"))
orbit = projected_track(orbital_terms(visits, 385.2),
                        *np.deg2rad([48.0, 60.0, 311.0]), axis=590.0)
region = int(visits.sid) >> 59
training = np.array([
    float(r["offset"]) for r in rows("uniform/results/field.tsv")
    if r["band"] == "3-4" and int(r["region"]) != region
])
m = np.median(training)
dev = np.sort(np.abs(training - m))
w = 1.4826 * np.median(dev)
w95 = dev[math.ceil(.95 * (len(dev) + 1)) - 1] / 1.96
for label, mean, width in [
    ("sky", 0, 0), ("subtract", m, 0), ("prediction", m, w),
    ("zero", 0, w), ("wider", m, w95), ("wider_zero", 0, w95)
]:
    fit = constrained_offset(visits.X, visits.y, orbit, mean, width, sigma=visits.sigma)
    print(label, round(fit["scale"], 4), round(fit["conditional_scale_error"], 4),
          round(fit["fractional_information_loss"], 4))
free = six_models(visits, orbit)
info = free["overlap"]
s_free = free["models"]["M4"]["orbit_coefficients"][0]
print("free", round(s_free, 4), round(1 / np.sqrt(info["rss_common"]), 4),
      round(info["common_power_loss"], 4))
```

Excluding τ Ceti’s region gives m = −95.52 μas and w = 127.41 μas. Exact subtraction of that prediction yields s = 0.562. The finite-width fit gives s = 0.736 and an information loss of 53.9%. Setting the mean to zero at the same width gives s = 0.780 with the same loss. The older full-bin illustration above uses all 188 comparison stars in the bin. The free-intercept result comes from `six_models`.

The predictive intervals in this example are sensitivity checks. At G < 4 the working width puts only 228 of 295 held-out measured offsets within 1.96 widths. Using the training 95th percentile as the half-range covers 282. That comparison includes possible orbital motion and measurement scatter. Use reliable matched calibration data and null trials before interpreting a detection.

## Compare matched fits

Each row below compares the same nuisance model with and without an orbit. Use the `vs` and `delta_rss` fields. Check `identifiable`, residual degrees of freedom, scaled condition, the gate counts and time coverage. An unidentifiable coefficient is reported as null.

| Null | With orbit | Nuisance terms in both |
|---|---|---|
| M0 | M3 | Sky design |
| M1 | M4 | Sky design and one free AL constant |
| M2 | M5 | Sky design, one free constant and independent gate contrasts |

The reference gate has the largest sum of visit shares. The first zero-point coefficient is its level. The others are differences in `contrast_order`. A single gate makes the last two rows identical. With several gates, `gate_power_loss` measures projection onto the full residual gate space. Adding squared cosines of nonorthogonal gate columns would double count some power. For four free orbital columns `principal_power_fractions` describes their overlaps with the offset space. There is no unique signed template until the orientation is fixed.

Without `--fixed`, each trial fits four linear coefficients in the order \(B,A,G,F\), for east then north. `--fixed` takes inclination, ascending node and argument of periastron in degrees. The Python projection routine expects radians. Periods and periastron epochs are in days. The epoch origin must match the visit table, J2017.5 here. For circular motion the epoch and argument specify phase together.

```bash
python3 community/gaia_al.py --period 365.25 --scan tau_scan.tsv
python3 community/gaia_al.py --period 385.2 --fixed 48 60 311 --median
python3 community/test_gaia_al.py
```

Use a fresh output filename. The default grid covers 20 to 1,600 days and includes 365.25 and 385.2 days. Supply `--trials trials.tsv --scan results.tsv` for columns `period`, `ecc`, `t_peri`. Only full-rank comparisons get a power fraction. Calibrate a search maximum by rerunning the entire selection and grid on matched simulations.

### Try observations that use several gates

Gaia DR4 source `1506900550093239680` is one of the selected main-run orbits at 9 ≤ G < 12. Its 97 visits include Gates 8, 9 and 10. Some visits mix gates. The example exercises all six models with enough independent columns to fit the contrasts.

```bash
python3 community/published.py 1506900550093239680
python3 community/published.py 1506900550093239680 --rho 0.5
```

Compare `M3` with `M0`, `M4` with `M1`, and `M5` with `M2` under each noise model. Inspect `gate_reference`, `contrast_order` and `support` before using the fitted gate differences. The gain from an extra parameter in a selected orbit does not establish the cause of an offset.

## Prepare another target

Read one star from CSV or TSV, optionally gzip-compressed. The bundled `uniform/input/visits.tsv.gz` requires `--source`. With no file the program uses `uniform/results/tau_visits.tsv`. The reduction and units are described in the project README.

| Column | Meaning |
|---|---|
| `source_id`, `transit_id`, `group` | One source, distinct visits and time group identifiers |
| `t_day` | Barycentric time relative to the chosen origin |
| `east`, `north`, `pf` | AL projections of east, north and unit parallax |
| `mu_e`, `mu_n` | Corresponding proper-motion design columns. Defaults use time in years times the direction coefficients |
| `mean_uas` or `al_uas` | AL measurement in μas, in the same frame as the design |
| `sigma_uas` | Visit standard deviation. Omission gives relative unit weights |
| `gate` or `gate_weights` | Single numeric gate or normalized precision shares such as `4:0.7,7:0.3`. Quote a mixture in CSV |
| `upper_flags` | Count of unresolved gate codes. The command line excludes flagged visits and reports their number |
| `colour_al` | Matching color coefficient for `--colour` with means |

For visits with more than one gate, form the shares from the CCD weights used for the mean. A median has no linear gate mixture. The `--median` option requires pure gates and uses equal weights for the bundled `median_uas` values. A color test on a median requires a matching `colour_median` column. For a known dense covariance use `--covariance errors.npy`, an array in retained row order in μas². The alternative `--rho` imposes a common within-group correlation as a sensitivity check.

## Apply an external prediction only after validation

Estimate absolute gate levels from other stars. Hold out entire sky regions or observing blocks, check residuals as a function of magnitude, color, gate and time and estimate prediction scatter **for a new star**. Uncertainty in the mean alone can be much smaller. If the target has poor coverage, the proposed correction is untested, or the held-out errors worsen, retain the matched fits and report sensitivity. Even when an average offset is highly significant, the same subtraction can reverse a particular orbit.

For an independent Gaussian prediction \(b\sim N(m,V)\) and gate share matrix \(Z\), the marginal comparison uses \(y-Zm\) and \(\Sigma+ZVZ^\mathsf T\) in both hypotheses. Keep all covariance terms. Adding another unrestricted intercept for the same effect loses the calibration information. The independent covariance formula needs modification if the target contributes to the prediction or shares unmodeled calibration errors with the training set.

A `--prior calibration.json` file supplies `source_id` as a string, the ordered numeric `gates` list, distinct string `training_ids` excluding the target, `mean_uas`, a square `predictive_cov_uas2`, and the boolean `validated_for_target`. The code checks these declarations. The validation itself must come from the study. Specify `visit_estimator` as `weighted` or `median`. Supply a noise model with the data, `--covariance` or `noise_cov_uas2`, using only one dense covariance. With `--export adjusted.npz` the output includes the adjusted means, full covariance, design, identifiers and trial columns.

Before using this method for discovery, simulate both zero and nonzero offsets and inject orbits over phase, orientation, amplitude and period at the observed visits. Include gate switching and realistic temporal correlations. Repeat every data cut and search step to measure false positives and recovery. The single-track Gaussian example in `worked_example.py` is a warning about an unwarranted subtraction. A survey false-positive rate needs its own experiment.
