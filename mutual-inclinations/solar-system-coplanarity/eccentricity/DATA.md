# Data, provenance and reproducibility

[Study overview](README.md) · [Statistical methods](METHODS.md) · [Source identifiers](inputs/sources.csv) · [File checksums](SHA256SUMS)

This release starts at the per-star likelihood grids. It supports new population integrations under the published grid assumptions, an independent calculation of the Solar reference, the primary total-deficit percentiles and the survey power bounds. It also preserves selected diagnostics from the original orbit fits, simulations and later sensitivity studies. Rebuilding the orbit chains, changing the measurement model or repeating the injections requires the underlying observing series and additional software.

## Finding a host

Start with [sources.csv](inputs/sources.csv), one row per primary host. Read `gaia_dr4_source_id` as a **string** to avoid rounding 17–19 digit identifiers in a spreadsheet. A blank `hip_used` indicates no calibrated early position entered this fit. Columns starting with `n_` give counts of Gaia transits, accepted CCD measurements and RV instrument-nights. The final two fields use a vertical bar to separate catalogue labels and instrument groups. The recovery of 56,477 CCDs, 6,425 transits and 9,592 RV nights was checked against the parent reductions.

[checked.csv](inputs/checked.csv) gives the pair, series, sampler stage and grid for each sample membership. Its 405 rows refer to 84 distinct solutions. Match `orbit` to [orbit_checks.csv](tables/orbit_checks.csv) and to the filename inside [grids](inputs/grids/). Use `case`, `host` and `model` in [orbit_posteriors.csv](tables/orbit_posteriors.csv). This last table covers the 82-, 70-, 62- and 46-host comparisons. The isotropic and H5 rows give alternative assumptions on the angular distribution. H5 mixes two Fisher components with scales of about 1.965° and 12° in proportions 1:3, chosen to place 5% of pairs within the Solar angle. Angles are in degrees and eccentricities are dimensionless.

The host [14 Her](inputs/jwst.json) appears as `HD145675`, and υ And as `upsAnd`. A worked lookup is `python3 code/compare.py --host HD145675`. To compare the two 62-star selections, change the case from `checked_catalogue` to `checked_same` and omit `--host`.

## Supported population fits

| Argument for `code/inference.py` | Hosts | Choice |
|---|---:|---|
| `checked` | 82 | Primary set with one joint orbit solution per host |
| `checked_mass` | 70 | Both listed masses or minimum masses at most 13 Jupiter masses |
| `checked_catalogue` | 62 | Archive screen with sufficient RV coverage |
| `checked_same` | 62 | Same hosts with the primary pair and period choices |
| `checked_forecast` | 15 | Historical [Handley et al. forecast](https://arxiv.org/abs/2611.40217), setting aside the interacting system GJ 876 |
| `checked_published` | 46 | Both companion labels matched to [Zhang et al.](https://arxiv.org/abs/2612.36627) |
| `checked_parent` | 68 | Host overlap with the larger Zhang et al. list |
| `checked_prior_half`, `checked_prior_double` | 82 | Slope prior standard deviations 0.5 and 2 |
| `checked_matched`, `checked_matched_mass`, `checked_matched_catalogue` | 82, 70, 62 | Common prior on the conditional Solar-angle fraction |

The [NASA Exoplanet Archive](https://doi.org/10.26133/NEA12) screen used default solutions on 2026 December 26, host distance within 150 pc, periods above 90 days, positive tabulated RV amplitudes and catalogue masses or minimum masses of 0.2–13 Jupiter masses. The two highest values of mass times period to the two-thirds power selected the pair. Of 66 qualifying hosts, four lacked usable RV series. For 47 UMa the catalogue design uses b–d instead of b–c. For HD 34445 it centers the outer period window on 5,700 days instead of 15,250 days. The mass cut and literature overlaps have different definitions.

The literature comparison uses normalized names and period-ordered pair labels from [Zhang, Thompson, Morgan, Bowler, Blakely & Millar-Blanchaer, Tables A.3–A.4, v1](https://arxiv.org/html/2612.36627v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Published inclination summaries do not enter the orbit likelihoods.

## Observations and attribution

- **Gaia.** The parent reductions used the [ESA Gaia archive](https://gea.esac.esa.int/), including `gaia_source`, `all_source_astrometry` and epoch astrometry. We acknowledge ESA's Gaia mission and the Gaia Data Processing and Analysis Consortium. See the [release description](https://arxiv.org/abs/2612.06191) and [astrometric solution](https://arxiv.org/abs/2612.03167). The reductions required at least five accepted astrometric-field CCDs per transit, applied barycentric time and perspective corrections and averaged the along-scan residuals and design columns at the J2017.5 reference epoch.
- **Hipparcos.** The early positions use [HipTyc-DR4 v0.4](https://github.com/sefffal/HipTyc/releases/tag/v0.4) and [Hipparcos 2](https://doi.org/10.1051/0004-6361:20078357). The matched geometry check follows the [operator implementation](https://github.com/sefffal/HipTyc/blob/v0.4/scripts/04_operators.py). [esa_source.json](inputs/esa_source.json) lists the 59 member checksums and paths in the Hipparcos 2 Interactive Data Access Tool export by Floor van Leeuwen and Daniel Michalik.
- **Radial velocities.** The main sources are [Rosenthal et al. 2021, Table 6](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/255/8/table6), [Perdelwitz et al. 2024, HARPS](https://doi.org/10.1051/0004-6361/202348263) and [Teklu et al. 2025, HIRES](https://doi.org/10.1051/0004-6361/202555034). `HARPS2024` and `Perdelwitz2024` refer to the same catalogue. After source-specific quality filters the reductions use inverse-variance means within instrument and integer Julian day and require at least two nights per group. Individual sources use different time conventions. See the references below for the original values.
- **14 Her.** The [JWST measurement](inputs/jwst.json) comes from [Bardalez Gagliuffi, Balmer et al. 2025](https://doi.org/10.3847/2041-8213/ade30f). The expanded velocity analysis uses the [Xiao & Feng public files](https://github.com/gyxiaotdli/mini_Agatha/tree/6bd3637f0b4edc59f33e9a9667c23b47bdfd8521/HD145675). The activity comparison includes an indicator and a 3,789-day sinusoid motivated by [Benedict et al. 2023](https://arxiv.org/abs/2305.11753).
- **Solar inputs.** [solar_elements.csv](inputs/solar_elements.csv) uses [JPL orbital elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html) and [mass parameters](https://ssd.jpl.nasa.gov/astro_par.html). The archived epoch sensitivity comparisons include initial conditions from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/).
- **Survey designs.** [California Legacy Survey](https://doi.org/10.3847/1538-4365/abe23c) stars supply observing schedules for synthetic experiments. The 697 schedules and 82 observed pairs answer different questions. They must not be added to get a sample size.

<details>
<summary>Additional RV references by target</summary>

| Hosts | Publications and catalogues |
|---|---|
| 75 Cet, HD 4732, HD 47366 | Sato et al. [2012](https://exoplanetarchive.ipac.caltech.edu/data/ExoData/0011/0011791/data/UID_0011791_RVC_001.tbl), [2013](https://arxiv.org/abs/1210.6798), [2016](https://doi.org/10.3847/0004-637X/819/1/59) |
| HD 164604 | [Arriagada et al.](https://doi.org/10.1088/0004-637X/711/2/1229), [Xiao et al.](https://arxiv.org/abs/2602.10919) |
| GJ 3512, HD 113337, ν Oph | [Morales et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/700/A242), [Borgniet et al.](https://arxiv.org/abs/1310.1994), [Quirrenbach et al.](https://arxiv.org/abs/1904.03557) |
| HD 1605, HD 67087 | [Harakawa et al.](https://arxiv.org/abs/1503.07636) |
| 7 CMa, HIP 111909, HD 94890, HD 87816, HIP 10090 | [Luque et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/631/A136), [Jenkins et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/704/A283), [Fontanet et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/699/A38), [Peña et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/709/A213) |
| HD 133131 A, HIP 5158, ι Dra | [Teske et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/152/167), [Lo Curto et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/512/A48), [Frink et al.](https://doi.org/10.1086/341629), [Hill et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/162/211) |
| HD 65216, HD 114386 | [Wallace et al.](https://github.com/awallace142857/HD65216), [Wu et al. Table 3](https://content.cld.iop.org/journals/1538-3881/171/3/189/revision1/ajae40f5t3_mrt.txt) |
| HD 142, HD 73526, HD 154857, HD 33844 | Wittenmyer et al. [2012](https://doi.org/10.1088/0004-637X/753/2/169), [2014a](https://doi.org/10.1088/0004-637X/780/2/140), [2014b](https://doi.org/10.1088/0004-637X/783/2/103), [2016](https://arxiv.org/abs/1512.07316) |
| Kepler-68, HD 191939 | [Bonomo et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/677/A33), [Lubin et al.](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/168/196) |

</details>

## Numerical files and checks

[grids.py](code/grids.py) stacks each host's `values` array in the order specified by [reference.json](inputs/reference.json) and checks the SHA-256 digest of the assembled array. Each NPZ is a little-endian float64 array of shape `(2, 129, 95, 3)`. The axes are angular family, angular-scale knots, maximum-eccentricity knots and shared eccentricity component. The construction used 513 transformed tilt knots before projection. Cubic interpolation coefficients can be negative. These arrays must be evaluated with the accompanying kernel. Treating their entries as counts or probabilities would change the likelihood.

[The numerical tests](tests/test_grids.py) compare the C99 evaluation with saved likelihood checkpoints for both angular laws, with and without a trend, on four samples. They also check the evidence calculation, nesting at zero slope and the geometry of the deficit integral. The two `population_*.npz` files contain 1,536 stratified parameter points per independent scramble of the primary trend fit and the eight scramble masses. They preserve population coordinates only. [deficit.py](code/deficit.py) can integrate those saved samples or regenerate them from the fit with `--from-fit`.

The original numerical environment used Python 3.9, NumPy 1.24.4, SciPy 1.8.0, pandas 2.3.3, Apple Clang 21 and one numerical thread on x86-64 macOS. The [requirements](requirements.txt) allow compatible newer versions. Scrambles and floating-point reductions can change across libraries. Compare scientific values and numerical errors in addition to file hashes. After changing software, use a fresh working copy for new fits so cached integrations cannot be reused inadvertently.

Production runs write `results.csv`, `intervals.csv`, `deletions.csv` and `integration.csv` under `tmp/replay/<case>/`, plus `curves.csv` for the six cases represented in [the archived curves](tables/curves.csv). Use `--only 0` for the half-normal or `--only 1` for two Fisher components. Partial runs write to separate subdirectories. Small `--quick` runs use `tmp/quick/` and cannot reproduce the reported estimates. The supplied reference tables remain unchanged.

After a full run, use `python3 code/check_replay.py checked` with the same case name. It compares every labelled row against the archive, reports numerical differences and exits with an error on a mismatch. The default floating-point tolerances are `--atol 1e-8 --rtol 1e-7`. These test numerical agreement in a matching environment. They have no statistical interpretation.

### Optional checks

```sh
node code/check_viewer.cjs
python3 code/power.py --angle five
python3 code/power.py --formal --method known
python3 code/hipparcos.py /path/to/ResRec_JavaTool_2014.zip
mkdir -p tmp
python3 code/index_sources.py /path/to/parent/data > tmp/sources.csv
cmp inputs/sources.csv tmp/sources.csv
```

The Node check exercises the offline script using a minimal in-memory document. The power calculation starts from [the compressed signal-distance bounds](inputs/power_distances.csv.gz) for 16 designs and three methods. The scan test requires the [ESA archive](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) or a directory with the 59 named files. The last two commands are for readers with the original reduced observing tables, which are outside this release.

## Reading the archived diagnostics

| Files | Interpretation |
|---|---|
| [Fits](tables/results.csv), [intervals](tables/intervals.csv), [curves](tables/curves.csv), [deletions](tables/deletions.csv), [integration](tables/integration.csv) | Compare matching cases and families. Fractions are in [0, 1]. Score differences are in natural log units. |
| [Orbit checks](tables/orbit_checks.csv), [denser runs](tables/dense_audit.csv), [chain influence](tables/chain_impact.csv) | A warning records a maximum split or folded rank statistic above 1.10, Kish count below 500 or a normalized weight above 0.02. Two warnings remain in the primary fit. |
| [Deficit](tables/total_deficit.csv), [mass sensitivity](tables/mass_deficit.csv), [profiles](tables/profile_summary.csv), [ratio](tables/ratio_summary.csv), [split](tables/split_summary.csv) | Fixed Solar weights, mass dependence and flexible alternatives. Profile endpoints correspond to one natural log unit of loss. |
| [Hipparcos audit](tables/hip_java_audit.csv), [assignments](tables/hip_java_assignments.csv), [fits](tables/hip_java_results.csv), [paired omissions](tables/hip_java_pairs.csv) | The `hip_java_` files match the ESA export. Keep these alternatives separate from the original projection. |
| [HD 82943](tables/HD82943_results.csv), [14 Her](tables/relative14_orbits.csv), [extended 14 Her fits](tables/wide14_summary.csv) | Individual checks on interacting dynamics, a resolved image and prior boundaries. These comparisons reuse hosts and data. |
| [Recoveries](tables/pair_recovery.csv), [contrasts](tables/pair_contrasts.csv), [power](tables/angle_power_bounds.csv), [eight-planet comparison](tables/eight_ceiling.csv) | Simulations or bounds under specified assumptions. |

The [14 Her comparison log](inputs/wide14_provenance.json) records the input digests, seeds and five small differences in rank diagnostics on two computing platforms. Their absolute differences are below 0.000007. The release retains the original platform's summaries. The rebuilt design has yet to be shown byte-identical across platforms. In [the rare-event diagnostics](tables/wide14_events.csv), 62 of 160 rows have weak support. Agreement of central estimates is insufficient to validate every tail probability.
