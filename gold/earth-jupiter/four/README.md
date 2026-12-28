# Matched false-alarm experiments

[Report](../Gaia_DR4_Earth_Jupiter.pdf) · [Inputs and references](../README.md#inputs-and-provenance) · [Parent census](FGK.md)

The experiment compares Gaia DR4 alone (G), Hipparcos plus Gaia (HG), Gaia plus CLS velocities (GR) and all three (HGR). A comparison always uses the same stars, orbital draws and shared-channel noise. Different channels retain their own noise and nuisance models. G and GR omit Hipparcos scans from the fit. G and HG omit the RV likelihood. Common stellar information, ephemerides, trend flags, nuisance templates and the preselected CLS sample remain in use across arms.

## Reproduction

Use the directory `gold/earth-jupiter` as the working directory in a checkout containing the shared inputs. The published summaries, including the per-star response counts, suffice for the following offline check. The release was run with Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.16.3, PyArrow 22 and ReportLab 4.4.10. No external fonts are needed for the updated PDF.

```bash
cd gold/earth-jupiter
python3 -m pip install numpy==2.3.5 pandas==2.2.3 scipy==1.16.3 pyarrow==22.0.0 reportlab==4.4.10
shasum -a 256 -c SHA256SUMS
python3 four/check.py
python3 four/report.py
```

To rerun all injections, start in a clean working copy. Intermediate peak arrays in four/cache, four/refined and four/se_cache allow resumption. Move the three directories aside before changing a model or a seed. The scripts overwrite their corresponding summary files. The full replay uses the original first-stage windows, stellar inputs and optional floating classifications in ../results relative to this README.

```bash
export WORKERS=6 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 four/injections.py
python3 four/harmonics.py
python3 four/mass.py
python3 four/calibrate.py
python3 four/rates.py
python3 four/small.py
python3 four/small_summary.py
python3 four/small_summary.py --equal
python3 four/sensitivity.py
python3 four/power.py
python3 four/expanded.py
python3 four/check.py
python3 four/report.py
```

Hardware and numerical libraries can change threshold ties, sampled mass classifications and the last digits of derived results. The report includes release-specific checks and narrative. Review both before using it for modified simulations. The initial report generator at the project root now writes a separate file.

## Experimental design

- A contains at least one giant with true mass in [0.1,13) Jupiter masses and orbital axis in [1,4) au. B contains at least one planet in [0.3,3) Jupiter masses and [4,8) au. S contains a planet of [2,10) Earth masses. Separate S runs cover [1,100) days, 100 days up to 1 au, and [1,4) au. These are mass classes. There is no assumed radius or composition.
- Each star contributes 1,199 blanks, 600 A, 600 B, 600 AB, 200 Jupiter–Saturn and 200 Jupiter-only injections, totaling 1,665,510. For each S band there are 349 blanks, 180 S, 349 B and 180 SB per star, totaling 1,555,260 across the three bands. The four arms reuse the realizations. Within each test, all pairs are reserved for evaluating sensitivity.
- Giant trials use a shared grid, free amplitudes by channel and sequential fitting. We exclude the first frequency within 7% when selecting the next peak. We rescore that peak with a three-harmonic null including local frequency derivatives. The original RV threshold and the astrometric cap are removed. We require two distinct periods within 15% of the signals. At fixed frequencies the physical parameter fits and the period search are separate steps.
- The S search starts with a 3.6–9 au outer grid. After a training-only cut we subtract a harmonic fit and rescale by residual variance. Inside 1 au the inner search uses the Gaia part of the residual in astrometry arms and RVs in the other arms. Matches require fractional period error below 2% and frequency error below half the inverse baseline. At 1–4 au the search uses the full arm and 15% tolerance. For chance checks, assign an unrelated S period to a B-only trial and require both that period and the real outer period.
- CLS K and C entries supply reference periods. The giant catalogue preselection uses 1–8 au and minimum mass below 13 Jupiter masses. The fitted positive reflex amplitudes use isotropic poles at fixed ephemerides and the reported axis. For S the isotropic projection approximation gives weight sqrt(max(0,1−(m/10)^2)) − sqrt(max(0,1−(m/2)^2)) at minimum mass m in Earth units. Inclination-dependent RV selection and coplanarity can change these weights. The hard-label test holds the true-mass response fixed.

## False-alarm definitions

For giants, 799 blanks and 599 singles train per-star cuts. A further 400 blanks and 300 singles of each type test them. The main rows report held-out rates with frozen cuts. The exact rows scale cuts on those empirical control distributions so exactly 1% of blanks give any trigger and 1% of singles give double triggers. The latter comparison is conditional on the control sample. Strict and loose variants target 0.5% and 2%. Noise-only and ratio variants use the original circular second peak as failure-mode diagnostics.

For S, 199 blanks and 199 B-only trials train per-band score scales. In the small_equal files, the stronger normalized score sets the first peak, and the weaker score conditional on the first passing sets the second. The operating points use 150 new blanks and 150 S plus 150 B controls per star. A balanced mixture defines the false-double rate. The exact 1% criterion is pooled over stars and applies separately to each experiment. It does not set equal contamination probabilities in the observed sample. The small files without equal use independent fixed inner and outer gates, each trained near 1%. These cuts yield different joint false-alarm rates.

## Output tables

- [Giant performance](results/performance.csv), [paired bootstrap](results/paired.csv), [S performance](results/small_equal_performance.csv), [paired S](results/small_equal_paired.csv) and [S signal matches](results/small_equal_catalogue.csv). Proportions are fractions. Bootstrap differences are absolute. Each resample draws 490 stars with replacement. The uncertainty holds calibration fixed.
- [Giant counts](results/response.csv.gz) and [S counts](results/small_equal_response.csv.gz) use a true state i and observed state j. The four codes are 0 empty, 1 inner, 2 outer and 3 both. Columns cIJ count correct period matches, rIJ count raw indications, and c4J and c5J refer to the solar controls. The first bit for the solar controls is Jupiter. Read names as strings. The threshold columns in small_equal give the original scales and the high and low multipliers. Periods are in years.
- [Giant R](results/rates.csv), [S R](results/small_equal_rates.csv), [robustness](results/sensitivity.csv) and [zero-pair probabilities](results/zero.csv). Use case exact, classification y for the main giant table. The ext variant applies shared external classifications. We form each star’s detected-state probabilities by multiplying [(1−b)(1−q), (1−b)q, b(1−p), bp] by its row-normalized response. Here b = P(B), p = P(inner | B), q = P(inner | no B), R = p/q. Only feasible giant cells receive a half-count. S uses empirical cells without smoothing. We use scrambled Sobol integration with 262,144 points for the primary giant fits and 131,072 for S. The centered prior has unit Gaussian log-odds contrast. Flat priors are uniform on b, p and q. Diagnostics at very low completeness describe prior dependence. At 1–4 au the chance match rate makes an S occurrence estimate unreliable.
- [Power](results/forecast.csv), [strata](results/strata.csv) and [broad FGK replication](results/expanded.csv) use 50,000 simulated surveys per null or alternative. A one-sided score test at nominal 3 sigma projects out local nuisance directions at the specified rates. The association test uses p = q as null and the gap test uses p = 0.90. No correction is applied across exploratory directions. Finite simulation tails vary across independent seeds. The matrix c assumes perfect period vetting and r counts raw flags including aliases. The baseline transfer smooths each cell toward its distance shell with ten pseudo-stars. The additional 919 early F candidates use the adjacent color bin in each shell. Unknown DR4 coverage, unresolved binaries and the small number of distant CLS stars limit these forecasts. Full CLS-quality RV coverage is hypothetical.

The analysis conditions on realized cadence and catalogue labels. New triggers remain unclassified. It does not reconstruct the adaptive follow-up probability, repeat complete true-mass inference on every injected trial or measure a causal planetary interaction.
