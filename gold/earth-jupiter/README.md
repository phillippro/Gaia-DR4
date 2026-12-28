# Outer Jupiters, inner giants and super-Earths

[English PDF](Gaia_DR4_Earth_Jupiter.pdf) · [Experiment and reproduction](four/) · [Giant recovery](four/results/performance.csv) · [Super-Earth recovery](four/results/small_equal_performance.csv) · [100 pc power](four/results/expanded.csv)

28 December 2026 · The four data combinations share 490 California Legacy Survey targets. The search uses the observed epoch schedules and residuals. We set both the blank trigger and the single-to-double false-alarm rates to 1% on empirical controls, separately for each comparison. An independent calibration check accompanies the giant results.

| Data | Both giant periods | 1–100 d super-Earth and outer Jupiter | Giant R, centered prior (95%) | Compact R, centered prior (95%) |
|---|---:|---:|---:|---:|
| Gaia | 0.254% | 0% | 1.00 [0.16, 4.69] | 1.00 [0.23, 2.76] |
| Hipparcos + Gaia | 2.743% | 0% | 1.03 [0.15, 4.80] | 1.00 [0.24, 2.73] |
| Gaia + CLS RV | 18.622% | 5.376% | 2.54 [0.66, 6.34] | 0.88 [0.16, 3.10] |
| Hipparcos + Gaia + CLS RV | 19.484% | 5.391% | 2.92 [0.79, 6.84] | 0.91 [0.16, 3.15] |

R compares the frequency of an inner class with and without a 0.3–3 Jupiter-mass planet at 4–8 au. The inner giant box covers 0.1–13 Jupiter masses at 1–4 au. For 2–10 Earth masses we also search from 100 days to 1 au and from 1 to 4 au. At 1–4 au the rate of chance matches nearly equals the nominal recovery. With RVs the giant association is sensitive to a few stars and to the prior. Both signs remain plausible for super-Earths. We find no robust evidence that the solar gap is rare. The nearby Hipparcos extrapolation is a survey forecast.

The result above supersedes the initial experiment below. The original search required an RV peak and had different thresholds. Its data products remain available to reproduce that analysis. Run the new [offline checks](four/#reproduction) from this directory.

---

## Archive of the initial RV-gated analysis

[First report](https://github.com/phillippro/Gaia-DR4/blob/a9dba469a1894eb4ff2819ce8ba5788124538b30/gold/earth-jupiter/Gaia_DR4_Earth_Jupiter.pdf) · [28 estimates](results/estimates.csv) · [Orbit fits](results/flexible_orbits.csv) · [Per-star recovery matrices](results/responses.csv) · [Hipparcos reduction](data/HIPPARCOS.md)

28 December 2026 · Exploratory analysis of 490 California Legacy Survey (CLS) stars with Hipparcos 2 intermediate astrometry and Gaia DR4 epoch astrometry. These are CLS-selected systems. The analysis makes no claim of new planet discoveries.

## First analysis and its original selection

A star is in A if it has at least one planet of 0.1–13 Jupiter masses at 1–4 au. It is in B if it has at least one of 0.3–3 Jupiter masses at 4–8 au. Lower bounds are included and upper bounds excluded. These are masses inferred from the orbit model. The occurrence ratio R is P(A | B) divided by P(A | no B). The Solar System is in B without A. The definition leaves 4–5.2 au outside A and is insensitive to terrestrial planets and ice giants.

| Analysis | Stars | R, median [95% interval] | P(no A given B) |
|---|---:|---:|---:|
| Uniform rate priors | 490 | 5.16 [1.50, 11.20] | 47.5% [10.9%, 83.0%] |
| Prior centered on equal odds | 490 | 2.49 [0.68, 5.96] | 72.4% [40.5%, 92.2%] |
| Host mass 0.90–1.10 solar | 193 | 3.38 [0.55, 9.33] | 52.8% [7.0%, 91.4%] |
| Solar mass and prior centered on equal odds | 193 | 1.42 [0.31, 4.17] | 78.6% [42.2%, 95.4%] |

The baseline gives P(A | B) = 52.5%, P(A | no B) = 10.1% and P(B and no A) = 1.74%. The last probability includes the rarity of B itself. Medians are taken after computing each derived quantity on posterior draws. There is little evidence that the absence of A is unusual among B hosts. HD 114783 and HD 141399 dominate the evidence for enhanced multiplicity. HD 4203 has 70.3% weight as a detected pair. Removing either of the first two stars brings unity into the 95% interval. Of 80 stars within 10% of solar mass and 0.10 dex of solar metallicity, only HD 13931 has a likely detected B.

The inference conditions on the realized RV follow-up and catalogue, matched identities, assumed planet distributions and screen. It does not deliver a volume-limited frequency, a full survey selection correction or an occurrence rate for complete Solar System analogues.

## Run the checks

Use the project directory as the working directory. The tested environment is Python 3.12 on Linux, with a C++ compiler for the floating orbit fits. The summary replay needs only NumPy, SciPy and pandas. It uses no network and does not change the released estimates.

```bash
cd gold/earth-jupiter
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python replay.py
g++ -O3 -fPIC -shared -o kepler.so likelihood.cpp
python check_orbits.py
```

The checksum file covers the supplied study files and the shared input tables read by the code. Check before regeneration. Machine-dependent floating point details can affect last digits and sampling paths. The orbit check compares 120 single and double Keplerian model evaluations against the Python projection and exercises assignment of nearby periods to distinct peaks.

## Rebuild the analysis

The scripts write into `results/` and overwrite like-named products. Run in a working copy of the repo with the supplied data. The injection script uses six parallel processes with the Linux fork start method. Set the BLAS thread variables before starting Python.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -fPIC -shared -o kepler.so likelihood.cpp
python data/frame_check.py --hip data --output results/frame.csv
python inject.py 384
python fit.py
python flexible.py
python solar.py
python population.py
python validate.py
python replay.py
python report.py
```

For the PDF install Lato Regular and Bold and point `LATO_DIR` to the folder containing the TTF files if outside the default Linux font directories. The prose in the report describes this release. If changing the model, review the prose and assertions before regenerating it. The large individual trial file `results/trials.parquet` is regenerated by `inject.py`. Population fits also write posterior resamples in NPZ format. Neither is needed by the summary replay. The separate offline archive supplied with the report includes the trial table and resamples.

## Inputs and provenance

* [Survey and match audit](../snowline/rv_feasibility/METHODS.md) and [target list](../snowline/rv_feasibility/results/targets.tsv) at [the input revision](https://github.com/phillippro/Gaia-DR4/tree/dfa87ea4d382a6dfe0c56d2bd5fdddfce44e1605/gold/snowline/rv_feasibility). The 719 CLS targets give 546 stars of 0.6–1.4 solar masses and log g > 3.9. Unique matches by identifier, parallax agreement within 10% and position within 0.1 arcsec give 493 stars. At least 13 retained DR4 transits leave 490. The other 56 are outside the joint analysis.
* [Rosenthal et al. 2021](https://arxiv.org/abs/2105.11583) and [pinned CLSI archive](https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables). From the shared velocities we remove 237 exact duplicate rows, retaining 84,375 RVs. Run `python data/prepare_cls.py` to re-extract the published signal parameters and jitter. For the alternative selection download the pinned stellar_parameters.csv and run `(cd data && python select_cls.py ../../snowline/rv_feasibility /absolute/path/to/stellar_parameters.csv)`. The scripts check the input hashes.
* [ESA Gaia](https://gea.esac.esa.int/archive/) and [AIP](https://gaia.aip.de/) supply Gaia DR4. We reuse the transit-level along-scan observations in the pinned audit, including scan angles, parallax factors, times and uncertainties. A robust cubic prefit flags one additional isolated point among 36,502 transits. No Gaia orbital catalogue entry is required.
* [ESA Hipparcos](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) supplies Hipparcos 2 Java data. The reduced 51,185 individual scans and reference table are in data/. See [the alignment and refit checks](data/HIPPARCOS.md). Regenerate with `python data/prepare_hip.py --out data`. This optional step downloads about 348 MB from ESA. The joint model uses the [frame calibration](../../rv-accelerations/HipDR4/frame.json). [HGCA](https://arxiv.org/abs/2105.11662) provides identity checks, distance and perspective RV. HGCA proper motions and catalogue astrometric parameters are not added as independent measurements.
* The [CLS membership table](../snowline/review_20261228/results/membership_719.csv) provides metallicity and the earlier sample flag. The 338-star sensitivity sample adapts [Li & Zhu, section 4](https://arxiv.org/abs/2603.01534) to the 490 targets. It requires Keck coverage before 2005, G < 8, B−V < 1.2, a main-sequence offset below 2.5 magnitudes in absolute value and seven named exclusions. It differs from their original list.

## Detection and classification

1. `model.py` fits common position, parallax and proper motion in a tangent plane at J2017.5, with reference frame offsets and spins, perspective correction, per-instrument RV offsets and jitter, a linear RV slope, reported curvature where appropriate and selected acceleration terms. It projects out published signal templates outside the target selection. Robust weights and the choice of nuisance terms are held fixed during injection.
2. `inject.py` generates the six states in the table below for each star. Mass and axis are log-uniform. Eccentricities have a Beta(0.867, 3.03) law truncated at 0.75. The default pair has random phases, an isotropic first pole and a 3 degree Rayleigh mutual inclination. We redraw crossing pairs and those spaced by less than sqrt(12) mutual Hill radii. This geometric approximation does not integrate long-term stability. Sign flips in 60-day blocks plus 0.25 standard deviations of extra white noise perturb clipped, fitted residuals.
3. The joint search sequentially subtracts three circular fits at shared frequencies corresponding to 0.85–10 au. RV and astrometric amplitudes are free during screening. A peak needs an RV chi-square improvement of at least 22 and a combined improvement of 55 with astrometry capped at 45. Periods are matched within 15% after the search with distinct peaks for two planets. The RV-only comparison uses the same threshold and a different null rate. The alternative RV screen retains joint mass estimates.
4. We match against K and C signals with CLS median axis in [1,8) au and minimum mass below 13 Jupiter masses. Of 61 signals on 52 hosts, 58 pass. The screening cannot include new signals or recover sources scattered in from outside the catalogue preselection. Of 438 stars without eligible CLS signals, 19 trigger, compared with a 0.99% raw null trigger rate for their schedules. They are not classified as new planets.
5. `fit.py` integrates over isotropic poles and RV amplitudes at published ephemerides, retaining the published axis for initial classification. Some fixed fits have low importance sample sizes. `flexible.py` replaces classifications for 12 influential systems (15 planets) with simultaneous fits of log period, two square-root eccentricity components, mean longitude, log amplitude, cosine inclination and node. Periods range from 1/1.25 to 1.25 times the CLS solution, widened to a factor of 2.5 for the outer HD 4203 planet. Two differential evolution runs start near the best of nine local fits with 32 walkers each, 1,750 steps, 750 discarded and thinning by five. We draw a shared stellar mass per posterior realization to calculate physical axes and masses. These are local solutions. Agreement between runs does not certify global convergence.

| Trial state | Injection | Meaning of first and second matches |
|---:|---|---|
| 0 | Noise | Raw trigger recorded separately |
| 1 | A | A, unused |
| 2 | B | Unused, B |
| 3 | A + B | A, B |
| 4 | Jupiter + Saturn at each real stellar mass | Jupiter, Saturn |
| 5 | A + B with independent poles | A, B |

There are 188,160 realizations per state and 1,128,960 total. In the trial table and the summary, match bits 1 and 2 mark the first and second planet. Value 3 means both. `solar.py` adds 188,160 two-planet trials with stellar mass fixed to one solar mass plus as many null trials. The PDF uses this second solar experiment. Results are period recovery rates and do not require precise true masses or reconstructed inclinations.

## Statistical model and products

* [windows.csv](results/windows.csv) gives star identifiers, counts, noise scales, the three peaks and catalogue matches. Read names as strings and Gaia source IDs as exact integers. [masses.csv](results/masses.csv) contains the fixed fits, [flexible_orbits.csv](results/flexible_orbits.csv) the replacements and [memberships.csv](results/memberships.csv) the final probabilities for *detected* classes. Orbital periods are years, axes au, masses Jupiter units and velocity amplitudes m/s.
* [recovery.csv](results/recovery.csv) gives aggregate matches, [solar.csv](results/solar.csv) the one-solar-mass control and [responses.csv](results/responses.csv) each star’s probability of a detected state given the true state. Impossible matches have zero weight. A half count stabilizes other cells. This conditional model assumes correct vetting and does not propagate recovered-mass errors or false identifications through synthetic orbit fits.
* `population.py` uses state probabilities (1−b)(1−q), (1−b)q, b(1−p), bp where b = P(B), p = P(A | B), q = P(A | no B). For each imputed detection vector it multiplies per-star probabilities after applying the response matrices. It normalizes each posterior before averaging over 256 imputations. The baseline uses independent uniform priors and 32,768 importance points. The skeptical case puts a standard normal prior on logit(p) − logit(q). The metallicity case imposes a common slope of 1.5 per dex in base-10 log odds with metallicities rounded to 0.1 dex and limited to ±0.6 dex. The lower and higher mass cases reweight each injected mass by powers −0.5 and +0.5.
* [estimates.csv](results/estimates.csv) has 2.5, 16, 50, 84 and 97.5 percentiles. The gap column is 1−p, joint_gap is b(1−p) and R is p/q. [predictive.csv](results/predictive.csv) is an auxiliary plug-in tail calculation conditional on detected B hosts with membership above 50%. It ignores membership uncertainty and is unsuitable for a standalone significance claim.
* [mock_surveys.csv](results/mock_surveys.csv) contains 2,000 simulations. `validate.py` calibrates on the first 192 trials per state and star, samples the other half, and fits each simulated survey with 8,192 points. At b = 0.04, q = 0.1 and true R = 1, 53 of 1,000 simulated surveys return a median at least as large as observed. This is a model check. It omits adaptive follow-up, recovered-mass errors and catalogue decisions. Selection, prior sensitivity and the very small number of pairs limit the evidence for an association.
