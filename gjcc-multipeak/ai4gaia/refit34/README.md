# Independent refits of the 34 period-boundary sources

[Research report, pp. 30–37](../AI4Gaia_Research_Report_EN.pdf) · [Individual decisions](targets.csv) · [Full fit results](fits.csv) · [Original selection](../results/refit_34.csv)

**Follow-up** · [Physical orbits for #12 and #17](physical/) · [Chinese report](../AI4Gaia_34_Refits_CN.pdf) · [Measured velocities and along-scan residuals](physical/results/observed.csv). The linked analysis infers dynamical mass with explicit host, offset, photocentre and multiplicity assumptions. The table below preserves the first-pass screening posteriors.

All 34 v0.6 first choices hit the same lower period limit for one initialization. This explains the repeated number. It does not explain the observed curvature. No full orbit is secure. Retain the following two high-priority acceleration candidates for new velocities.

| DR4 source | Gaia transits | RVs used | Gaia-only robust RV slope (km/s/yr) | One-orbit P16 / P50 / P84 (days) |
|---|---:|---:|---:|---:|
| 3675257498632709248 | 60 | 39 | +0.815 | 4,499 / 8,303 / 14,468 |
| 1956818887114347904 | 163 | 66 | +0.815 | 5,608 / 10,497 / 19,771 |

For both, a curved sky path and an independent velocity trend fit comparably well or better. The source IDs are authoritative. Indices follow the input CSV, including its tie order. Read source and transit IDs as strings or int64. Never use a spreadsheet’s floating-point conversion for identifiers.

## Reproduce offline

The compressed input contains all 2,858 accepted transits of these targets in the original observed v0.6 field data. Reuse the screened transit-level observations rather than rerunning the CCD reduction. No injected trials are fitted. The parent ZIP is optional for verifying the extract. No catalogue period or machine-learning score enters the prior. Use Python 3.12 from this directory, with the dependencies in [requirements.txt](requirements.txt) installed. Run in a working copy to preserve the checked-in tables for comparison.

```bash
python -m pip install -r requirements.txt
python prepare.py
python verify.py
python orbit.py --jobs 4
python joint.py
python robustness.py --jobs 2
python offsets.py
python sensitivity.py
python targets.py
python verify.py
```

To verify the stored input against the original archive, use `python prepare.py --benchmark /path/to/GJCC06_benchmark.zip`. This also accepts its decompressed member path ending in `SB.json.gz`. A smoke fit for just the two leading targets is `python orbit.py --jobs 2 --rows 12 17`. The full downstream workflow requires the cache for all 34 stars. The sampler writes two 8,192-draw files per target. The column order in the draw matrices is `orbit.KEYS`. Joint resamples contain 1,024 rows for plotting. Use the complete reweighted draws for probabilities. The code checks direct dense Gaussian integrals against projected likelihoods and finite differences against the RV basis. Exact draws can vary by numerical library.

## Evidence and period columns

- [orbit.py](orbit.py) fits the along-scan coordinates using years relative to JD 2457936.875 TCB. The design is east, north, their proper motions, parallax, sin(3ψ), cos(3ψ), and the signed field template. A common zero-mean visit covariance assumes correlation 0.25 for connected visits separated by at most 0.3 d. Project out the shared linear terms with flat priors.
- Uniform log period over 10–36,525 d, uniform eccentricity on [0,0.9] and uniform mean anomaly. North = AX + FY, east = BX + GY. With C the fixed error covariance, k the noise scale and r the angular scale, marginalizing the Gaussian coefficients yields covariance k²(C + r²HHᵀ). Independent log-uniform k and r span 0.65–30 and 0.01–30 mas. This induces a non-isotropic orientation prior. Controls use t²/2 and t³/6 with the same scale bounds in mas/yr² and mas/yr³. Only likelihood ratios within this shared design are reported.
- Per run, 65,536 Sobol points initialize a three-stage adaptive importance sampler. A nine-component mixture retains a 1/8 uniform contribution. Out-of-domain draws carry zero weight. Only the last 65,536 proposals determine each run’s evidence. Two independent seeds give 16,384 astrometric draws per star. `ess_min` concerns importance sampling before resampling, and `ess_rv` concerns subsequent RV reweighting. Repeatability does not exclude missed modes.
- [joint.py](joint.py) reweights the orbit by a shared RV phase and argument of periastron. The signed amplitude prior is Gaussian with dispersion 10 km/s. Sign absorbs node ambiguity. A signed amplitude leaves light ratio and velocity amplitude independent of the angular orbit. A separate dark-secondary check links the two via angular semimajor axis, parallax, inclination, period and eccentricity with equal node probabilities. This check assumes positive parallax and imposes a numerical 0.01 mas minimum. No component masses are assigned.
- Each instrument gets a free velocity offset. Error floors in km/s are RVS 0.30, APOGEE 0.15, BOSS 3, LAMOST MRS 1, LRS 3 and RAVE 1. Integrate common jitter on a log-uniform 0.03–200 km/s grid. A comparison line uses a Gaussian slope with dispersion 3 km/s/yr. Six isolated measurements vanish on marginalizing their offsets. A zero RV contribution without a series indicates missing evidence. All catalogue means are excluded from the likelihood.
- `lnB_ast`, `lnB_acc`, `lnB_jerk` are natural log evidence gains vs uniform motion with the same nuisance terms. `lnB_rv` is the incremental log evidence of orbit-shaped RVs vs constant velocities, averaged over the astrometric posterior. `dlnB_arc` subtracts max(acceleration, cubic) plus max(constant RV, linear RV) from joint log evidence. This is a comparison with the best of several models. It is not a posterior odds ratio against the union. The polynomial fits are descriptive and may capture a real long-period orbit.
- `prob_long` is P(period > observed astrometric span | one orbit, data). `prob_beyond_old` is the analogous tail beyond 3,343.78265 days. `prob_old5` uses a ±5% band. None measures the probability of a companion. The 16th, 50th and 84th percentiles can summarize multiple modes. Uncertainties omit model inadequacy and the original sample selection.

## Follow-up rules and stress tests

[targets.py](targets.py) assigns the first matching code below. These are retrospective observing priorities. Thresholds have not been calibrated as discovery cuts.

| Code | N | Rule |
|---|---:|---|
| V | 2 | Sky log gain ≥10, RV log gain >5 and all RV group/year deletions >5. |
| B | 4 | NSS resolved neighbour. Review image windows and extra companions. |
| G | 3 | NSS goodness of fit >10, geometry removes >70% of curvature gain, or adding six nuisance terms improves the cubic by more than 6 ln(N) + 10. |
| W | 3 | Astrometric log gain <10. Recheck the noise model. |
| T | 3 | Less than 95% posterior beyond the span, or RV gain >5 that becomes negative after one deletion. |
| A | 19 | Remaining astrometric arcs. No persistent independent RV confirmation. |

[RV deletion results](rv_delete.csv) use the first 1,024 draws of each independent astrometric run, 36 jitter points, and delete connected groups separated by gaps longer than 4 d, years anchored at JD 2455197.5 or instruments. The separate [robust trends](spectroscopy/rv_trends.csv) use a Student-t(4) fit to RVS with years anchored at JD 2457388.5. [Instrument offset tests](offsets.csv) assume Gaussian dispersions relative to Gaia of 0.5, 1, 3, 1.5 and 4 km/s for APOGEE, RAVE, BOSS, LAMOST MRS and LRS, then double them. These are assumptions, not measured zero points.

[Prior tests](sensitivity.csv) include restricting r below 3 mas, tying RV amplitude to a dark companion, and checking ±10% windows around catalogue best fits. The photocentre mass function in solar masses is (angular semimajor axis / fitted parallax)³ / period in years² for positive parallaxes. A luminous secondary alters it. No catalogue correction for parallax bias enters the fit. For 32 stars with a mean RV the largest estimated 95th percentile perspective shift is <0.04 microarcseconds. The separate field test includes a perspective correction where the catalogue supplies the ingredients. See [geometry checks](systematics.md), [catalogue comparisons](catalogues/README.md) and [RV provenance](spectroscopy/README.md).

Credit ESA/Gaia/DPAC, the Gaia Archive and Flatiron mirror, Hipparcos, El-Badry et al. for OpenOrbit and gaiamock, SDSS, LAMOST, RAVE and CDS/VizieR. Reuse the original data under the corresponding archive terms.
