# Same-field covariance in Gaia DR4 epoch astrometry and G photometry

[Read the ten-page report](Gaia_DR4_Self_Supervised_Calibration.pdf) · [Within-sweep covariance](results/covariance.csv) · [Later scans](results/revisits.csv) · [Held-out performance](results/performance.csv) · [Paired comparisons](results/contrasts.csv)

This experiment asks how much of a star's residual can be predicted from **other stars observed by the same Gaia telescope**. Each fit learns coefficients in one Magellanic Cloud and applies them in the other, in both directions. Predictions use reference stars in the target field. The test measures post-fit residual scatter on a selected sample with 13 ≤ G < 16.

| Channel | Same-sweep covariance | Normalized correlation | RMS before → after | RMS reduction (95% interval) | Variance reduction |
|---|---:|---:|---:|---:|---:|
| Along-scan (AL) | 164.2 µas² | 0.0135 | 113.27 → 111.21 µas | 1.82% (1.40–2.28%) | 3.61% |
| G band | 0.738 mmag² | 0.0400 | 4.331 → 4.224 mmag | 2.45% (1.81–3.18%) | 4.85% |

The table uses the eight-predictor ridge model. A two-predictor model using the sweep average and reference stars of similar colour and magnitude reduced the RMS by 1.83% and 2.42%. The paired intervals for the extra gain from geometry include zero. The cross-star AL–G covariance was 0.61 µas mmag (95% interval −0.76 to 2.09). The evidence favours testing separate channels first. The transformer described in the report is a proposal.

![Mean residual products versus AF4 time lag and across-scan separation, for AL and G](results/joint.png)

Among 14,597,897 unordered visit pairs, stars separated by 10–90 arcsec had average covariances of 350 µas² and 1.109 mmag². At 0.50–0.75° the values were 125 µas² and 0.648 mmag². Along-scan separation covaries with time. Each visit spans multiple CCDs, so short time bins have overlapping exposure windows. The SMC supplies 73% of the pairs.

![Cross-star covariance and pointwise bootstrap intervals on return scans by the same telescope](results/revisits.png)

All 156 pairs of sweeps in the first revisit bin were about six hours apart. At 30–90 days the AL covariance remained positive at 95.2 µas² (41.2–161.0), while the G interval included zero. Gaps in Gaia's sampling and the per-source fits complicate interpretation of the time dependence.

## Reproduce the analysis

Use Python 3.12 and Bash from a checkout of this repository. The 14 public ESA Parquet files total 2.78 GB. Allow at least 4 GB of free space for the cache, subsets and calculations. Run with assertions enabled.

```bash
cd epoch-covariance
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python fetch.py input
bash run.sh input rerun
diff -qr results rerun
```

The downloader verifies file sizes and SHA-256 hashes against the [AL manifest](astrometry_sources.csv) and [G manifest](photometry_sources.csv). To reuse a cache of the original Parquet files, pass `--cache /path/to/cache` to the downloader. The analysis scripts only use local inputs. An independent rerun reproduced all CSVs and figures in the same environment. BLAS, fonts and platform differences can change the last digits or image bytes.

## Observations and residuals

1. [The fixed source list](stars.csv) contains 1,120 stars per 0.5°-radius field, centred at (81.28°, −69.78°) and (13.19°, −72.83°) in equatorial coordinates. In each field, 1,000 candidate Cloud members (B) were sampled from four equal-area annuli and 120 foreground stars (F) were selected by corrected parallax above 1 mas plus four standard errors. The original selection required finite colour, RUWE below 1.30 and at least 20 visibility periods. The two populations are combined in this analysis. The list fixes the input sample without requiring a new catalogue query.
2. [reduce.py](reduce.py) reads 191,917 astrometric and 178,307 G photometric transits. For AL, it requires at least five AGIS-used AF1–9 CCDs, excludes blended and multiple-peak transits, and averages centroids and design terms with inverse variance weights including source excess noise. For G, it requires five or more positive, finite, unflagged AF fluxes with finite positive errors, then converts the mean flux to a relative magnitude in mmag. Catalogue G enters the matching model only as a static property. The two epoch products join on integer `source_id` and `transit_id`, yielding 150,011 quality-matched visits. AF4 timestamps agree within 1 ms where both are present after the barycentric correction.
3. [sample.py](sample.py) fits the five-parameter AL design and a constant G magnitude by equal-transit least squares. It clips either channel twice at five times the scaled median absolute deviation (MAD), with floors of 20 µas and 0.5 mmag. Each star must retain at least 35 visits, full design rank and scaled MADs at most 600 µas and 8 mmag. The [retained sample](results/counts.csv) includes 488 LMC and 731 SMC stars, 85,319 visits, 371 sweeps and 108 observing episodes.
4. Within each field, a change in telescope or a gap above 120 seconds starts a sweep. All retained sweep durations are below 61 seconds. Transit IDs identify individual detections. Different stars are paired by sweep, using the AF4 time at Gaia and the telescope decoded from the transit identifier. Pairs closer than 10 arcsec are excluded.

## Estimation and controls

- [measure.py](measure.py) centres residuals by source for the covariance calculation. In each bin, the covariance is the mean cross-product of residuals of different stars. The normalized value divides by the mean of the two endpoint second moments. The cross-channel product averages the two orderings. The table gives absolute lag in seconds, across-scan and sky separation in degrees, and separate results by Cloud. Row bin 0 is the same CCD row. Near pairs have lag below 3 s and across-scan separation below 0.075°. Far pairs have lag at least 20 s and separation at least 0.30° across scan.
- [long_lags.py](long_lags.py) computes cross-products between distinct sweeps of the same telescope, weighting all eligible distinct-star pairs equally. Lag is the difference of sweep median times. The plot omits the bin with three sweep pairs between 12 hours and two days and the empty two-to-seven-day bin.
- For prediction, each field has five fixed source folds. A query excludes its entire fold in every channel and excludes nearby stars within 10 arcsec. The reference weight is the squared ratio of a scale (100 µas or 3 mmag) to that reference star's standard deviation, clipped to [0.08, 5]. Each weighted sum is divided by the sum of weights plus 3. Predictors include the sweep mean, time and across-scan kernels, CCD row and similarity in catalogue BP−RP and G. The design projection removes any predicted component absorbed by the stellar fit. Regressions are separate for each channel, with training RMS scaling and a ridge penalty of 0.02 times the training count. See the [coefficients](results/coefficients.csv).
- `pass` uses the sweep alone, `colour` adds colour and magnitude matching, and `kernels` uses all eight predictors. The `shuffle` control permutes reference residuals within each source and telescope and refits the coefficients. RMS is weighted by visit. The quadrature column is the square root of the difference in mean squares. The direct RMS drop is in `rms_drop`.
- The pointwise 95% intervals use 2,000 resamples of [observing episodes](results/episodes.csv) within each Cloud, split by gaps longer than seven days. Pairs spanning episodes get the product of the two resampling multiplicities. Uncertainties condition on the selected sample and fitted models. The performance table also gives a separate star bootstrap. [check.py](check.py) verifies that perturbing all residuals of a withheld fold leaves its predictions unchanged for fixed masks, checks independent matrix sums and computes paired contrasts.
- [An AL-only rerun](results/astrometry_only.csv) without the G requirement gives a 2.11% RMS reduction across 2,197 stars. [Magnitude bins](results/magnitude.csv) show how gains vary across the two fields.

## Scope and attribution

These measurements describe two dense fields and a selection favouring relatively stable stars. Repeated pairs, shared sky signals and errors in the stellar model can contribute. The fitted correction has yet to be validated for parallax, planet sensitivity or coherent astrometric signals. Injection and recovery tests should include both the targets and the reference population when signals are spatially coherent.

This work uses data from the [European Space Agency mission Gaia](https://www.esa.int/Science_Exploration/Space_Science/Gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for DPAC has been provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. See the ESA DR4 descriptions of [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and [CCD photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html).
