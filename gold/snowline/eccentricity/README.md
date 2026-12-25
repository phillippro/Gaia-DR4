# Companion mass, eccentricity and the Gaia DR4 snow line

[Five-page research note](output/pdf/Snowline_OpenOrbit_Gilbert_EN.pdf) · [OpenOrbit paper](https://arxiv.org/pdf/2612.30798) · [Gilbert et al.](https://arxiv.org/pdf/2612.37650) · [Earlier recovery analysis](../recovery/README.md)

**23 December 2026.** Mean fitted eccentricity increases with inferred companion mass on both sides of the GOLD membership split. In the 4–10 Jupiter-mass bin the mean at the nominal snow line is within 0.001 of the equally weighted flank mean. The data support a mass association among selected candidates. They leave the physical origin, number of populations and any occurrence peak unresolved.

## What changed

The [22 December Snowline study](https://github.com/phillippro/Gaia-DR4/tree/d0644a15ac53fe3fa3169e4d3f6be08ab66d9dde/gold/snowline) used OpenOrbit v2.4 at 5–20 Jupiter masses. Here we reselect the archived rows at 0.8–23, retain the original warning cuts, match exact Gaia DR4 IDs, compare OpenOrbit and Gaia NSS eccentricities on the same stars and test the two distribution families emphasized by Gilbert et al. We also replay the GJCC pilot over the wider mass range it supports.

The [OpenOrbit authors](https://github.com/kareemelbadry/gaiamock#openorbit-v24) identify v2.4 as the paper release. The inputs here are the project's **candidate extract** and working list. The full [Caltech Box release](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3) could not be retrieved during this run. The optional FITS check below has been tested with small fixtures. No full-release match statistics are claimed.

The [Gilbert et al. preprint](https://arxiv.org/pdf/2612.37650) fits Gaia epoch astrometry and models the joint eccentricity and mass distribution with selection effects. Their eccentricity sensitivity enters the fit. Their approximate mass completeness affects the joint distribution, with no change to the conditional eccentricity curve (§5). The working list lacks those posterior samples. Its masses put 645 of 1,800 systems below 23 Jupiter masses, while the paper describes 656 in its planetary-mass analysis. We use the paper's bin boundaries and reported transition coordinates as diagnostics. We keep the authors' posterior results and our point-estimate calculations distinct.

## Catalogue results

| Inferred mass in Jupiter masses | All unflagged, n | Mean e | GOLD overlap, n | Mean e | Outside GOLD, n | Mean e |
|---|---:|---:|---:|---:|---:|---:|
| 0.8–4 | 96 | 0.343 | 53 | 0.360 | 43 | 0.323 |
| 4–10 | 368 | 0.396 | 190 | 0.395 | 178 | 0.397 |
| 10–23 | 174 | 0.456 | 55 | 0.469 | 119 | 0.451 |

- In the full unflagged selection the high-minus-low difference is +0.113 (95% bootstrap 0.071 to 0.154). Outside GOLD it is +0.128 (0.073 to 0.180). Restricting to 0.6–1.0 solar masses, 200 pc and 300–3,000 days leaves 421 stars and a difference of +0.119 (0.063 to 0.174). These limits do not reconstruct all GOLD selection criteria. Only seven of the 96 lowest-bin candidates are below 2 Jupiter masses.
- [El-Badry et al., §6 and Fig. 14](https://arxiv.org/pdf/2612.30798) report a substantial population of nearly equal-brightness binaries that can masquerade as faint companions. Their estimated twin fractions apply to their colour-selected sample. We did not transfer those fractions. The 84 candidates in 10–13 average 0.456, similar to 0.457 for the 90 in 13–23. Even a zero warning mask cannot rule out an unresolved stellar pair.
- The 4–10 linear snow-line profile contains 63, 222 and 65 hosts in the inner, central and outer bands. A further 18 lie outside. The centre minus the equal-weight flank mean is −0.0004 (−0.0378 to +0.0368). It is +0.0091 (−0.0499 to +0.0699) outside GOLD. A fixed period places 219 hosts in the centre, with 151 in both centres. Its outer band contains only five hosts. A fixed radius leaves one.
- At 10–23, the corresponding linear contrast is +0.0768 when all screened orbits are counted, +0.0015 when excluding bit 4 and −0.00003 with no warnings. In the first calculation the central and outer means are both about 0.60. The period estimates of warning-bit-4 systems are used **only** to illustrate the effect of an unsafe selection. See [OpenOrbit §§3.5–3.6](https://arxiv.org/pdf/2612.30798).
- Gilbert et al. §7.3 use joint mass and eccentricity samples to assign populations. We count only point fits in the eccentricity windows [0.075, 0.325] and [0.405, 0.655]. For 2–8 Jupiter masses, where the nominal mass boxes overlap, the high-window shares among the two windows are 22/42, 77/157 and 22/44 from inner to outer. Other eccentricities remain in the table. These fractions are descriptive.
- Among 244 paired orbits in 4–10, the two pipelines place 67 in different windows including 11 direct low-to-high or high-to-low changes. Holding mass and radial bins fixed, the same stars give contrasts of +0.0071 for OpenOrbit and +0.0088 for NSS. The two pipelines use shared observations.

## What transfers beyond GOLD?

Gilbert et al. Table 6 report a WAIC difference of 12.6 ± 7.1 in favour of a Rayleigh plus Gaussian mixture over a beta density in 4–10. Their evidence is provisional. We fit a separate, simpler experiment on selected **OpenOrbit** eccentricities. The fixed training set contains 190 stars with GOLD IDs. All 178 remaining OpenOrbit stars in the mass bin form the test set. We score the natural log density assigned to each held-out e. Larger is better.

| Test | Stars | Mixture minus beta, total nats | Fixed-fit SE |
|---|---:|---:|---:|
| 4–10, constant densities | 178 | −1.05 | 2.91 |
| Same, approximate GOLD limits | 79 | −0.79 | 2.09 |
| 4–10, mass-dependent | 178 | −0.48 | 3.16 |
| 4–10, mass-ratio-dependent | 178 | −0.21 | 2.80 |
| 0.8–23, mass-dependent | 340 | +2.23 | 4.04 |
| 0.8–23, mass-ratio-dependent | 340 | +2.73 | 3.53 |

The primary mixture gains 4.00 total nats in training. The held-out difference of −1.05 has a central 95% resampling range of −13.86 to +4.77 when **both** sets are resampled separately and both models refitted in each of 2,000 trials. The two components peak at 0.212 and 0.487, yet the fitted mixture has only one maximum, near 0.455. The beta maximum is near 0.343. Removing each of the 12 sky pixels from both samples in turn and refitting gives −0.0308 to +0.0034 nats per test host. Cross-validation only among the 178 outside hosts, holding out one sky pixel at a time, gives −0.86 total nats.

The outside and overlap hosts differ in median distance (163 and 125 pc), host mass (0.890 and 0.753 solar masses) and companion mass (7.14 and 6.55 Jupiter masses) in 4–10. Catalogue membership depends on the fitted signal. This test probes transfer across selected host sets using a common instrument. It cannot replicate a posterior-level WAIC comparison, confirm or reject two intrinsic populations, or establish separate formation channels.

## A source-level check

The [1,800-row audit](results/gold_audit.tsv) keeps every GOLD source. Of these 1,024 appear in the union, 877 have OpenOrbit values there, 311 pass the broader screen and 298 enter the primary sample. Among those 298, changing from OpenOrbit to working-list masses moves 21 to another mass bin or out of range. An empty field means unavailable in this extract. It does not imply a non-detection.

The [ten examples](inputs/table8_examples.tsv) contain the source identifiers and selected numerical fields printed in Gilbert et al. Table 8. The [matched table](results/table8_audit.tsv) links all ten to GOLD, five to the candidate union and three to OpenOrbit solutions. For 180905465620289024 the working-list period is 1,641.7 days while OpenOrbit gives 1,439.3. Source 193705911271296384 is a published S example with an e mode of 0.381, outside the nominal high window. The authors use at least 50% posterior mass inside the joint box. We assign no new G or S labels. The full electronic table and joint posterior draws were unavailable here.

The [31 follow-up hosts](results/transitions.tsv) have different answers to the questions “is m at least 3.7 Jupiter masses?” and “is the companion-to-host mass ratio q at least 0.0044?” Those approximate transition coordinates come from [Gilbert et al., Fig. 9 and surrounding text](https://arxiv.org/pdf/2612.37650). Nineteen have an agreeing NSS solution. Fifteen of those preserve both sides under the NSS mass estimate and appear first. The secondary sort is decreasing minimum fractional separation from the two thresholds under OpenOrbit. For example, 28239998382321152 has m = 4.25 and q = 0.00380, with NSS m = 4.77 and q = 0.00427. The ordering ignores uncertainties. Joint orbit and host-mass inference is needed to distinguish the two scales.


## Injection experiment

The [GJCC v0.6 replay](https://github.com/phillippro/Gaia-DR4/tree/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06) supplies native gaiamock 1.1.0 decisions. The bundled 25,698 injected orbits cover 735 pilot stars in 12 regions at 1–23 Jupiter masses. There are no trials below 1. The same geometry has empirical and synthetic noise versions with paired controls. Each geometry is a single row. The empirical background resamples measured residuals. The synthetic branch checks dependence on the noise model. Pooling would duplicate orbits. We reuse recorded decisions and do not refit the epoch data.

For 4–10 Jupiter masses and 300–3,000 days, 3,776 injections on 678 stars give the following results on empirical residuals. Period recovery requires detection **and** relative period error below 5%. A returned period alone does not count.

| True e | Orbits | Detected | Recovered | Rate per draw | Matched-star rate |
|---|---:|---:|---:|---:|---:|
| 0.075–0.325 | 1,060 | 83 | 57 | 5.38% | 5.01% |
| 0.405–0.655 | 1,022 | 54 | 33 | 3.23% | 2.04% |
| Other | 1,694 | 84 | 62 | 3.66% | — |

The last column uses the 310 stars with input in both windows, averages within each star and then weights stars equally. The matched gap is +2.97 percentage points (host bootstrap 1.25 to 4.91). Omitting one of the 11 contributing regions at a time gives 1.64 to 3.89 points. The synthetic gap is 3.64 points. Draws can differ in period, mass and orientation. Within the approximate GOLD limits only 45 matched stars in six regions remain. Their rates rise to 22.28% and 9.95%. The strong dependence on the host sample is a reason to avoid correcting the observations with these rates.

The [forward calculation](results/projection.tsv) assigns the same smooth true eccentricity distribution at every mass and propagates it through the recorded decisions. Trial weights are proportional to original cell width in ln P times width in ln m divided by the full geometry allocation for that star. This gives a log-flat target in period and mass. The input e proposal is uniform below 0.9. We either retain that proposal or multiply by e(1−e)² for a Beta(2,3) distribution on the same support. Each stage normalizes its surviving weights. In 4–10 the weighted mean **true** e changes from 0.396 at input to 0.329 after detection and 0.321 after empirical period recovery. Only 48 stars supply those 152 recovered draws, with an effective host count of 32. In 1–4 only eight stars supply 14 successful draws. No inference here extrapolates to e above 0.9.

The compact trials lack fitted orbits, native warning flags and the same stellar denominator as the candidate list. Apparent inverse-efficiency corrections would conflate true and fitted bins. The next experiment should retain non-detections, scan times, fitted periods, masses, eccentricities, covariance or posterior samples, flags and both selection outcomes. Inject physical companions including luminous twins. Test whether a known moving peak can be distinguished from a fixed-period population on held-out sky regions.

## Estimators and conventions

- Source IDs are signed 64-bit integers. Keep them as strings or integers when importing. All mass bins are lower inclusive and upper exclusive. The 109,140-row union has 89,542 OpenOrbit fits. We use the archived `o_ok`, `clean`, `d`, `M1`, `om` and `o_flag_bits` fields. The main cut requires `o_ok` and `clean`, distance up to 500 pc, host mass M from 0.6 through 1.4 solar masses, 0.8 ≤ m < 23 Jupiter masses and zero flags. The paired cut adds `n_ok`, 0.8 ≤ `nm` < 23 and the archived `sagree` criterion (agreement within 5% in period and 30% in mass). The working list supplies membership only in the main calculation. Its period and mass are retained for comparison.
- With P in days we use q = m/(1047.35 M) and a³ = (P/365.25)² (M + m/1047.35) in au³. The three scales are 2.7 M au, 2.7 (M + m/1047.35)^(1/3) au and 2.7 au. The middle one fixes P to 365.25 × 2.7^(3/2) days. We reuse [the original band code](../recovery/analyze.py) at −0.225, −0.075, +0.075 and +0.225 in log10(a/scale), lower-inclusive. The radial contrast is mean e at centre minus half the sum of the two flank means.
- The reported mean, difference and radial intervals use the 2.5 and 97.5 percentiles from 10,000 host resamples, seed 30798. Mass differences use independent draws from disjoint bins. Profiles resample within radial bands and omit intervals if any band contains fewer than five hosts. The matched pilot uses 10,000 paired host resamples, seed 619122026. Omission ranges are sensitivity checks. None of these intervals accounts for orbital uncertainty or multiple comparisons.
- The adjusted mass slope regresses e on an intercept, log2(m/6), ln(distance/100 pc), ln(M/0.8) and ln(P/1,000 days). In 4–10 we separately add both central-band indicators with the above controls and optionally their four squared log terms. The linear-band coefficient is +0.022 ± 0.020 with linear controls. The difference between the two coefficients is +0.050 ± 0.031. Robust HC3 standard errors use one row per host. The joint-centre table gives normal 95% intervals. Substituting log q for log m with log M included spans the same linear model.
- Predictive densities integrate to one over 0 < e < 1. For x = log2(m/6) or log2(q/0.007), beta shapes are 1 + exp(p0 + p2 x) and 1 + exp(p1 + p3 x). The mixture combines a truncated Rayleigh of scale p0 and a truncated Gaussian of location p1 and scale p2. Its Gaussian weight is logistic(p3 + p4 x). Constant models fix slopes to zero. We use the bounded maximum-likelihood fits in [predict.py](predict.py) with multiple mixture starting points. Minimum scales of 0.02 and 0.08 give the same primary result as 0.04 to the reported precision. The single beta is constrained to be unimodal. Modes use an interior grid spaced by 0.0001.
- The fixed-fit score SE equals the sample standard deviation of paired log-score differences times the square root of test count. The 2,000 refits use seed 37650. Sky groups use integer floor division of the source ID by 2^59, giving the 12 level-zero pixels in the [Gaia DR4 source identifier](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html). These are distinct from the pilot's 12 named regions.

## Reproduce offline

Run in `gold/snowline/eccentricity` with the original `../Snowline_OpenOrbit_repro.zip` and sibling `../recovery` present. The distribution includes these files. Use the analysis environment for the first three commands and a Python with ReportLab for the fourth. No data downloads are needed.

```bash
python -B -m unittest -v test_study
python -B study.py
python -B study.py --refit
python -B report.py
```

The default compares 21 tables to the references. The `--refit` command also checks all 2,000 train/test resamples and takes several minutes. For a new output folder, add `--out /tmp/snow-e-new`. The report uses the checked references and the written interpretation for this snapshot. If regenerating with a different numerical stack, inspect optimizer convergence and any alternative mixture optima before replacing reference values.

The analysis was run with Python 3.9.7, NumPy 1.26.4, pandas 1.3.4, SciPy 1.13.1 and PyArrow 21.0.0. Astropy 5.3.4 is needed for the optional FITS comparison and its two tests. The PDF was built with Python 3.9.0 and ReportLab 5.0.1. The separate original study specifies its own Python 3.12 setup. The environment files list the tested versions.

### Optional pilot regeneration

The replay uses the [v06 layout, manifest and 12 region files](https://github.com/phillippro/Gaia-DR4/tree/ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06) from commit `ff090391eabf1ef3dbb642987c9c87f07258c407`. It validates the input hashes and the ordering, noise versions and trial bins for all 2,000,000 records. See the [pilot description](../recovery/README.md) for seed and hit-code semantics. The SHA-256 of the uncompressed new extract is `173141faf600e2f2b1c04b218027d391e58453d6c8b3d182dc58f93f96f04fe9`.

```bash
python -B ../recovery/prepare.py --v06 /path/to/gjcc-multipeak/v06 --mass-min 1 --mass-max 23 --out /tmp/snow-e.csv.gz
python -B study.py --pilot /tmp/snow-e.csv.gz
```

### Optional full OpenOrbit audit

For the complete uncompressed [official release](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3), use a new output directory.

```bash
python -B audit_release.py /path/to/OpenOrbit_v2.4.fits --out /tmp/snow-v24-audit
```

The reader checks the [project release digest](https://github.com/phillippro/Gaia-DR4/blob/de902b8a7539153efcb454d23b4bfad73a35196a/wd-openorbit/upstream/get_openorbit.py), file size, row width, strict ID order, 4,141,690 rows and 3,670,350 zero masks. It checks all 89,542 archived periods, eccentricities and warning masks. It writes full-release matches for the union of 109,916 candidate and GOLD IDs with orbital errors and long-period statistics. Additional matches require the original host estimates and contamination screening before use. The audit never changes the primary sample.

## Output guide

| Files under [results](results/) | Contents |
|---|---|
| `screened.tsv`, `gold_audit.tsv`, `table8_audit.tsv`, `transitions.tsv` | 1,583 screened hosts including flagged controls, the full working list, the printed examples and the threshold disagreement list. |
| `means.tsv`, `mass_differences.tsv`, `profiles.tsv`, `windows.tsv` | Host statistics, mass and radial contrasts and window occupancy. Rows can overlap. Missing values indicate insufficient support. |
| `slopes.tsv`, `joint_centres.tsv` | Mass associations and conditional central-band terms. |
| `nss_stability.tsv`, `nss_windows.tsv` | Paired solution differences and counts by window. `nss_agree` uses OpenOrbit e, `nss_e` substitutes NSS e on identical stars and bands. |
| `density_parameters.tsv`, `predictive_scores.tsv`, `held_out.tsv`, `refits.tsv` | Fitted model parameters, log scores, individual held-out values and the bootstrap fits. The `4-10_outside_sky` rows use only non-GOLD hosts. |
| `curves.tsv`, `modes.tsv`, `test_histogram.tsv` | The two primary densities, grid maxima and histogram of held-out e. |
| `injections.tsv`, `matched_stars.tsv`, `projection.tsv` | Draw rates, paired host means and forward-weighted true eccentricities. `p5` and `p1` require detection plus 5% or 1% period agreement. Rates and gaps are fractions. |

In catalogue tables `outside` refers to stars outside GOLD, `overlap` to shared IDs, `common` to the tighter host and period cuts and `common_outside` to both restrictions. In profile count columns `outside` counts stars beyond the three radial bands. `screened` includes warnings, `warned` includes all nonzero masks, `bit4` selects masks containing 4 and `no_bit4` excludes just that bit. Pilot `period` uses 300–3,000 days and `common` adds the tighter host and distance limits.

Credit [ESA/Gaia/DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), [El-Badry et al.](https://arxiv.org/abs/2612.30798), [Gilbert et al.](https://arxiv.org/abs/2612.37650) and the [Gaia-DR4 project](https://github.com/phillippro/Gaia-DR4). The original archive SHA-256 is `85d65ab1a0b03ac172e4ad7b71ecd73360b2fb0f3f7a2cc7a4ca80432cc9c5e3`. The two papers and the full FITS file are not redistributed.
