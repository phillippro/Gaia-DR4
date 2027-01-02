# Systematic Along-scan Offsets Can Mimic One-year Orbits in Gaia DR4 Astrometry of Bright Stars

ApJL working draft · Revision 6 · 2 January 2027 · [中文摘要](#中文摘要)

**[Read the Letter and Appendices A–E](output/pdf/Letter.pdf)** · [Appendices only](output/pdf/Appendices.pdf) · [Download supporting data](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip)

[Download the starter ZIP](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip) · [Use your own data](community/README.md#prepare-another-target) · [Inspect the selection test](extension/Selection.md)

Gaia observes a nearly constant along-scan displacement when the parallactic ellipse is rotated by 90° at each epoch. A systematic offset can therefore mimic a one-year orbit even after fitting parallax. At G < 4, offsets in comparison stars predict the displacement sign of 29 of 31 orbits with periods of 310–410 days. At 4 ≤ G < 5 the median offset reverses sign and the 18 orbits split evenly.

**Revision 6** tests the rotated ellipse directly. Replacing the negative unit offset with the negative across-scan parallax factor for each visit preserves all 49 signs at G < 5 in the central period interval. The largest change in the weighted cosine is 0.00178. See [Section 4.1](output/pdf/Letter.pdf#page=4) and the entry named `rotated_parallax` in the [verification record](checks/verification.json).

The sample contains 1,592 comparison stars and 3,123 orbital solutions selected using nine common magnitude bins and the same coverage cuts. The [earlier magnitude study](../across_G/) and [97-host study](../../annual-candidates/) use different samples.

## Check the evidence

The [complete Letter](output/pdf/Letter.pdf) contains all five appendices before the references. The [reading extract](output/pdf/Appendices.pdf) preserves the manuscript page numbers and references. Use the complete manuscript for journal review. The separate PDF is for readers of this repository. See the [AAS Style Guide](https://journals.aas.org/aas-style-guide/) and [ApJL length guidance](https://journals.aas.org/the-astrophysical-journal-letters/).

| Appendix | Question | Data in the [download](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip) |
| --- | --- | --- |
| A | How can an AL offset survive parallax fitting? | `A_geometry.tsv` and `A_tau.tsv` give the two projections and τ Ceti’s 59 visits. |
| B | Which stars pass and how much could missing stars change the median? | `B_coverage.tsv` and `B_offsets.tsv` include all 4,820 drawn stars and the nine magnitude bins. |
| C | Could the selection cuts favor one displacement sign? | `C_bright.tsv`, `C_selection.tsv` and `C_trials.tsv` separate the observed signs from the paired simulations. |
| D | How much sensitivity does a calibration preserve? | `D_recovery.tsv` and `D_width.tsv` compare matched searches and predictive widths. |
| E | Do the other observations support the reported orbits? | `E_fits.tsv` and `E_series.tsv` give the joint fits and each projected measurement for τ Ceti and HD 33564. |

For a short independent check, unzip [Supporting_data.zip](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip), enter `Gaia_AL_support` and run `python3 check_data.py`. Add `--projection` with NumPy installed to recompute the two projections, the held-out calibration and the circular velocity bounds. The [table guide](support/README.md) gives units, denominators and source products.

## Try the method

Unpack [the starter ZIP](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip) and run the following commands inside `Gaia_AL_quickstart` with Python 3 and NumPy. No archive login or repository clone is needed.

```bash
python3 community/quickstart.py
python3 community/quickstart.py --demo-dir example
```

The first command fits the 59 observed visits of τ Ceti. The second also writes a new folder of simulated two-gate data, a calibration, fit statistics and the full adjusted covariance. See [the instructions](community/Quickstart.md) and Section 7.1. For a real target, begin with paired fits and test any calibration on independent data. Keep the induced covariance in both hypotheses. The example offset is specific to the test.

## Start here

| File | What to look for |
|---|---|
| [Letter](output/pdf/Letter.pdf) | Line-numbered manuscript with four figures, one table and Appendices A–E |
| [Source](source/Letter.tex) | AASTeX manuscript including [Appendices.tex](source/Appendices.tex) and [vector figures](source/figures/) |
| [TeX package](output/Letter_TeX.zip) | The eight files used in the three-pass PDF build |
| [Abstract](output/Abstract.txt) | Plain Unicode text |
| [Observer guide](community/README.md) | Runnable τ Ceti example, weighted cosine, six matched models and propagation of prediction errors |
| [Selection control](extension/Selection.md) | Precision split, observing schedules, simulated peaks and limits of the experiment |
| [New experiments](extension/README.md) | Inclination, annual motion, full period searches, prior widths, seeds and output definitions |
| [Recovery by magnitude](extension/results/search.tsv) | Thresholds, trigger counts and paired tests of injected orbits |
| [Bright orbits](uniform/results/bright31.tsv) | One row per published 310–410 day orbit below G = 4 |
| [Table 1](uniform/letter_table.py) | Print the numerical rows from the analysis files |
| [Verification](checks/verification.json) | Source counts, numerical checks, PDF digests and tested software versions |
| [Offline replay](checks/offline_replay.json) | Comparison with a separate reconstruction from the supplied inputs |

This working draft has no byline. The author list and affiliations can be entered in [authors.tex](source/authors.tex). The manuscript includes acknowledgments and a disclosure of AI assistance. The [working abstract](output/Abstract.txt) exceeds the [ApJL guideline of 250 words](https://journals.aas.org/the-astrophysical-journal-letters/). The [local count](checks/word_counts.json) is 279 words with TeXcount, or 289 when counting whitespace-separated items including mathematical symbols.

## Results to check

**Orbital power absorbed by a free AL offset.** [Figure 1c](source/figures/geometry.pdf) compares two circular orbits at the same 385.2-day period, using the same 59 visits and weights for τ Ceti. After fitting the five astrometric parameters, a free AL offset absorbs 57.7% of the remaining orbital power for the orientation and phase reported by K26. Varying the orientation and phase gives a maximum loss of 93.3%. Appendix A shows why the same 93.3% also gives the fraction of residual offset power that a circular orbit can fit.

**Two directional predictions.** At G < 4, 29 of the 31 central orbits have the predicted displacement sign, 27 have the predicted sense of circulation and 25 satisfy both. Only two of eight adjacent-period orbits satisfy both. All use the same measured elements. A parallax-like ellipse and its rotation have the same inclination in the ideal model. The inclination alone cannot attribute a signal to the AL constant.

**Orbital precision and selection.** In [Figure 2d](source/figures/sample.pdf), Q is the fitted semimajor axis divided by its formal uncertainty. Here, all 26 bright central orbits with Q < 5 agree with the prediction, compared with three of five with Q ≥ 5. All eight adjacent-period orbits have Q ≥ 5. A half turn on the sky preserves Q and changes the sign. The split is exploratory. In a separate circular search with randomly oriented orbits and resampled residuals, the fractions of selected central peaks with positive signs are 50.0% at zero offset, 94.7% at the comparison prediction and 5.2% at its negative. These are conditional simulations. They cannot determine the fraction of real companions in the catalog.

**Uncertainty in the offset.** We paired 2,445,312 injected signals across seven fits on 1,592 comparison stars. Training excludes the test star’s sky region. For the 151,040 central injections at G < 4, the primary empirical cut yields 11.58% recovery with a free offset, 14.81% with a Gaussian prior centered on the training median and 14.63% with the same width centered on zero. The gain over a free offset falls to 0.02 percentage point at the stricter cut. At G ≥ 4 the five-parameter fit gives the highest recovery of the four models in Figure 3 in every bin at the primary cut.

Only 228 of 295 measured offsets at G < 4 lie within 1.96 working widths. A follow-up [width check](extension/Width_check.md) raises coverage to 282 and gives about 13.4% recovery for either center. The controls can contain companions. These tests compare recovery at the adopted amplitudes and thresholds. They cannot measure the survey false-alarm rate, confirm a companion or establish a universal correction.

**Why the two τ Ceti examples differ.** Section 4 uses the full bin median of −88.3 μas. Section 5 holds out τ Ceti’s region, giving a median of −95.5 μas and width of 127.4 μas. Treating the regional median as exact gives an orbital multiplier of 0.562. Propagating the stated width gives 0.736. A free intercept gives 0.765. See the [target estimates](extension/results/target_scales.tsv) for formal errors of the constrained fits and the [worked data example](community/README.md#allow-uncertainty-in-a-predicted-al-constant) to reproduce all three fits.

## Original sample and sensitivity checks

The comparison sample is fixed across every test. Of the 1,697 comparison stars drawn, 1,592 passed and 105 had fewer than 20 visits. All 3,123 selected `OrbitalAlternative` stars passed, including 1,084 at 310–410 days, 1,036 in the shorter interval and 1,003 in the longer one. The actual sampling of those same orbits supplies the synthetic annual test. All primary counts include the previously omitted interval from G = 3.81 to 4.

Among the 31 bright central orbits, 29 align with a negative offset. The two opposite signs fall in the restored interval. Every base HEALPix region has more positive than negative signs, although each contains only one to five orbits. A rotation can also give a large absolute cosine. The signed comparison carries the directional information.

For the same 31 bright orbits, the median absolute change in fitted amplitude is 38% of the published amplitude for the bin medians and 75% for straight lines within bins. Refitting the comparison and orbit samples with the same extra terms also matters. With an extra color coefficient the change is 19%. With a difference between the two fields of view it is 25%. With both it is 25%. All 31 signs are stable. These percentages describe how the fitted coefficient of a fixed orbit responds to subtraction. They give no false-positive rate. The method does not establish a cause for the offset or supply a reliable correction for every star.

At 9 ≤ G < 12, 121 of 192 main-run orbits in the central interval have positive cosines. The median offset of the comparison stars in that bin is +0.41 μas. Its 95% interval includes zero. Applying this median changes amplitudes by a median of only 0.03%. See the [sensitivity tests](uniform/results/sensitivity.tsv) for the exploratory split by orbital precision.

The independent velocities test specific physical interpretations. τ Ceti is a separate K26 case, absent from both lists. Its reported circular orbit and a dark companion would imply much more velocity variability than observed. HD 33564 is a member of the supplementary 4–5 bin. Its large velocity signal illustrates why a high cosine alone is an unsafe veto. The joint fits leave the long-period information in the Hipparcos–Gaia proper-motion difference untested.

## Reproduce locally

Run the commands from `tau-ceti/apjl_followup/annual-orbits` in a working copy. After installing the dependencies, the standard analysis runs offline. It starts from the bundled visit measurements and coverage ledger. Raw CCD downloads are optional.

For a small checkout of just this revision, start in a new directory.

```bash
git clone --filter=blob:none --sparse https://github.com/phillippro/Gaia-DR4.git
cd Gaia-DR4
git sparse-checkout set tau-ceti/apjl_followup/annual-orbits
cd tau-ceti/apjl_followup/annual-orbits
shasum -a 256 -c SHA256SUMS
```

Use [the tested package versions](requirements.txt) with Python 3.9. Create a virtual environment and run the offline checks. The verification command does not require TeX. For this working copy, `--draft` reports the overlength abstract as a warning. Omit that flag for the strict 250-word check. All other checks apply in both modes.

```bash
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B reproduce.py --verify-only --draft
```

For a specific rebuild, choose one of these commands.

```bash
python3 -B support/package.py --check
python3 -B build.py
python3 -B reproduce.py --paper-only --draft
python3 -B reproduce.py --analysis-only --jobs 3
python3 -B reproduce.py --jobs 3 --draft
```

The final command runs the full analysis, typesetting and checks.

- `build.py` writes the TeX package, unpacks it in a temporary directory, compiles it three times with shell escape disabled and extracts the appendix pages with PyMuPDF. The TeX ZIP also builds independently by running `pdflatex Letter.tex` three times.
- `--verify-only` runs the community tests and both starter examples, then checks the samples, measurements, inclination, projections, fitted amplitudes, search accounting, reported numbers, figures, both PDFs and the TeX archive against existing results. It also compares all 11 downloadable tables to the analysis products and runs the standalone checker on an unpacked copy. It does not run TeX.
- `--paper-only` builds the data ZIP, recounts the main text and appendices separately, and rebuilds both PDFs and the TeX archive. It then runs the same verification. The checks refer to this text and these scientific results. Review the matching checks if you change the findings or prose.
- `--analysis-only` regenerates the selection, measurements, alternative fits, projections, recovery experiments, selection simulations, cases and vector figures. It then updates the data ZIP. The prose stays in `source/Letter.tex` and `source/Appendices.tex`.
- The `--jobs` option controls only the injection runs. The default uses two processes. Use `--jobs 1` for serial execution. BLAS threads are limited to one per process by the driver.

We used Python 3.9, NumPy, SciPy, Matplotlib, PyERFA and PyMuPDF. The versions are in [verification.json](checks/verification.json). The Letter needs pdfLaTeX with the AASTeX dependencies, `booktabs` and `bm`. The class is included. TeXcount supplies the [local word estimates](checks/word_counts.json). The local ExoFit cross-check is optional.

The [published file hashes](SHA256SUMS) refer to the checked-in files. A rebuild can change PDF dates and archive metadata. The [replay record](checks/offline_replay.json) covers an independent regeneration of all 61 analysis files and four figures. The public plans omit editorial context. The record retains the original hashes for provenance.

## Selection and denominators

The dated [selection plan](uniform/Design.md) records the rules and knowledge of the earlier work. This is a retrospective study. The slope and spatial sensitivity checks were added during the revision. They do not determine membership. Each star belongs to at most one primary bin. The 4,715 retained stars supplied 382,807 visits formed from 3,363,775 accepted CCD measurements. The pre-cut observation count includes all 4,820 stars and is 3,377,082.

1. For the orbit sample, query `gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_two_body_orbit_supp` with `solution_type='OrbitalAlternative'`. Of 19,569 distinct sources with 210 ≤ P < 510 days, one lacks a G magnitude. Keep main and supplementary processing separate. The three 100-day intervals start at 210, 310 and 410 days. All intervals are closed on the left and open on the right.
2. Take comparison stars from `gaiadr4.gaia_source`. Exclude any source with either period in the same full range in the two-body or multiple-orbit tables of either run. Exclude the five nearby examples named by K26. A direct source-ID veto avoids reliance on the catalog multiplicity flag. Some comparison stars may have companions.
3. Require public epoch astrometry. The common G bins are below 3, 3–4, 4–5, 5–6, 6–9, 9–12, 12–15, 15–18 and 18 or fainter. Take the first 192 eligible sources by increasing archive `random_index`, or all if fewer. The orbit cap applies separately by run and period interval. The selected fractions do not estimate catalog prevalence.
4. For G < 6 the comparison frame starts from all 6,595 entries. At G ≥ 6 the input files retain the first 216 public candidates per bin, enough to apply the exclusions before taking 192. These ordered prefixes are assembled from contiguous ranges of the archive index. A separate pass verifies all 1,080 identities and indices. The two additional gaia_source entries found by direct queries have no matching all_source_flags record. Their saved flag responses contain the header only. `eligible_in_frame` in `selection.tsv` is the count in this working frame. It does not give a census of the fainter sky.
5. Verify the raw number of accepted astrometric-field CCD observations for every source using `all_source_astrometry`. A transit contributes one visit if at least five of its nine astrometric-field CCDs pass `used_by_agis_al`. A gap longer than seven days starts a new time group. Require at least 20 visits, ten groups, and rank six for the sky design plus one constant. Apply exactly the same test to both lists. Retain the failure ledger without replacements.

[ESA’s DR4 notes](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#MissingNSSBright) explain why supplemental NSS solutions lack epoch flags and are omitted from certain multiplicity counts. We use the same single-source flags for both samples. Individual CCDs, weights and refitted amplitudes may differ from those of the exoplanet pipeline. The published orbital templates use the catalog elements, including their eccentricities and times of periastron. The synthetic geometry test uses circular orbits, with a small eccentricity in the harmonic check. Both case studies use circular orbits.

## File guide

Filenames in the following table are relative to `uniform/`. Tables ending in `.tsv` use tabs, including gzip-compressed files. Angles of AL displacement are in μas unless the column indicates mas. Read identifiers as strings. The role `reference` and filenames beginning `field` denote the single comparison sample. The column `fov` denotes an optical field of view.

| Files | Reproducibility role |
|---|---|
| `Catalog_queries.adql`, `input/catalog_check.json` | Query text, parameter checks and exclusions |
| `input/oa_parent.tsv.gz`, `input/orbits_*.csv` | Periods, orbit constants, magnitudes, indices and epoch availability |
| `input/field_parent.tsv.gz`, `input/field_exclusions.tsv`, `input/nearby.tsv` | Comparison candidates, veto reasons and five K26 examples |
| `results/selection.tsv`, `roster.tsv`, `coverage.tsv`, `flow.tsv` | Eligible counts, draw order, per-star outcomes and aggregate losses |
| `input/ccd_known.tsv.gz`, `input/ccd_*.csv` | Underlying single-source CCD totals |
| `input/visits.tsv.gz` | Accepted visits of all retained sources in coverage order |
| `results/field.tsv`, `fields_by_G.tsv`, `orbits.tsv`, `orbits_by_G.tsv` | Per-star measurements and primary results |
| `results/nuisance_stars.tsv.gz`, `nuisance_field.tsv`, `nuisance_orbits.tsv` | Per-star fits, paired comparison medians and central-orbit sensitivities with alternative sky terms |
| `results/changes.tsv`, `track_checks.tsv`, `track_checks.json`, `circular.tsv` | Amplitude changes, independent numerical checks and period response |
| `results/region_folds.tsv`, `gradient_*.tsv`, `sky_check.tsv`, `attrition_bounds.tsv` | Held-out predictions, exploratory slopes, sky sensitivity and missing-value bounds |
| `results/sensitivity.tsv`, `stability.tsv`, `cache_overlap.tsv` | Period, precision, measurement, weighting and acquisition-history checks |
| `input/case_elements.tsv`, `input/tau_espresso.tsv.gz`, `input/hd_elodie.tsv` | Case-study assumptions and velocity data |
| `results/cases.json`, `tau_*.tsv`, `hd_*.tsv` | Numerical fits and all observations and curves in the case-study plots |

## Visit measurements

In `reduce.py`, AF1–AF9 occupy indices 1 through 9 in each length-ten array. Time in `t_day` is barycentrically adjusted TCB in days relative to J2017.5. The sky coefficients in `east`, `north`, `mu_e`, `mu_n` and `pf` use a common distance factor for the first-order perspective and observer terms. A missing catalog parallax or radial velocity contributes zero to the corresponding term. The two proper-motion coefficients use years. The orbital terms use the actual mean time and the direction coefficients of that visit.

Each CCD has precision \(1/(\sigma^2+\epsilon^2)\) from the centroid variance and single-source excess noise. Use normalized precisions for each visit mean and all its design columns. The visit standard deviation is the inverse square root of total precision, converted to μas. For numerical convenience `mean_uas` removes a fitted CCD sky model. Its mean is in the span of the visit design, so removing it leaves the refitted residual projections unchanged. `median_uas` is a separate sensitivity estimator after that subtraction. The primary fits keep the precision matrix fixed. For the 31 bright central orbits and HD 33564, the verification also runs the public tool twice. It checks the cosine and fitted amplitudes for independent visits, then compares a full covariance factorization at within-group correlation 0.5 with direct block whitening. `b_ccd` independently fits all accepted CCDs in the qualifying visits.

`p_al` and `p_ac` are the parallax factors used in the geometric illustration. `colour_al` is a sensitivity column. `gate_weights` contains each gate’s share of the accepted precision. `gate4` and `saturated` count CCD measurements. `saturated` means that bit 8 of `ccd_proc_flags` records removal of at least one saturated sample. It does not measure the severity of saturation. A code in `upper_flags` warns about unresolved gate bits. `fov` follows the transit identifier convention, 1 preceding and 2 following.

The nominal pointwise intervals in Figure 2 use 10,000 star resamples for comparison medians, with seed 29122026. Orbit sign intervals use the equal-tailed exact binomial construction. They do not include shared instrument errors, selection, or multiple testing. The sensitivity study excludes one base HEALPix region at a time, with the region determined by the most significant source-identifier bits. The star-by-star held-out errors and the extrema of changes to a fixed set of 31 orbits answer different questions. The attrition bounds place every failed star below or above all observed offsets in its own comparison bin. They cannot constrain sources outside the draw.

## Matching the observation models

In the primary analysis we remove the five sky columns from the offset and the published orbit. The comparison sample uses those same columns when fitting offsets. In the checks in `nuisance.py`, we repeat both steps after enlarging the sky design in three ways. These alternatives were examined during revision.

1. Fit a free coefficient for the public AL color factor, averaged with the same weights as each position.
2. Fit an additional difference between viewing directions. The column is −0.5 in the preceding field and +0.5 in the following field. The shared intercept is then the arithmetic mean of the two field offsets.
3. Include both extra columns.

Within each trial, we recompute comparison medians in the original bins. We use identical bootstrap draws to compare the medians. All fits use the same stars, visits and weights. No trend with magnitude inside a bin enters these three checks. The separate within-bin slope test uses the primary sky fit. The results describe different assumptions about calibration. They are not confidence limits.

The roster records the counts from its initial query. In 123 comparison stars the published `gaia_source` count differs from `all_source_astrometry`. The latter gives the counts that match the single-source flags for every star. The difference in these tables did not remove any star. The separate sensitivity check below changes which parallax enters the distance factor. The fitted parallax remains free in both reductions.

## Sources and optional raw replay

The Letter contains the scientific references. The [Gaia DR4 documentation](https://gea.esac.esa.int/archive/documentation/GDR4/) and [Gaia Archive](https://gea.esac.esa.int/) describe the products. The [preceding study](../README.md) describes the parent analysis. This directory carries the inputs needed for offline reproduction. The earlier raw products are identified in `uniform/input/*sources.json` and `uniform/input/raw_sha256.json`.

The ESPRESSO series is the standard ESPRESSO19 product from [DACE](https://dace.unige.ch/). We group by integer Julian day and take the medians of the exposure times and velocities within each night. The ELODIE velocities were digitized from [Galland et al. (2005)](https://doi.org/10.1051/0004-6361:200500176). Two Hipparcos intermediate-astrometry files are included, retaining scans with positive errors. The solver uses separate mission sky fits and one velocity mean. It keeps the reported orbit parallax for the velocity conversion and rescales the Gaia and RV errors once per source from the separate circular fits. The phase test minimizes velocity scatter over the entire circle at the measured times. It fixes the reported size and inclination and is distinct from a fit over their uncertainties.

[Raw replay counts](checks/replay.json) and [the parallax sensitivity test](checks/perspective.json) record checks made with the original packets. The visit archive is already included. To check the raw data independently, the first command below writes a request list without making network requests. The second downloads batches from ESA, verifies coverage, and compares the reduced visits. It can take hours. Rerun the same command to resume.

```bash
python3 -B uniform/epoch_replay.py --cache fresh_epochs --manifest requests.tsv
python3 -B uniform/epoch_replay.py --cache fresh_epochs --download
```

### Input parallax in the distance factor

After the optional download, repeat the parallax check with the same cache.

```bash
python3 -B uniform/perspective.py --cache fresh_epochs
```

The two source tables give different input parallaxes for 2,388 of the 4,715 retained stars. For those stars we repeated the CCD reduction with `all_source_astrometry` parallaxes in the perspective and observer terms. We kept the other stars and all selection rules fixed. The comparison medians are unchanged, all 3,123 orbital signs are preserved, and the maximum absolute change in the cosine is below 0.000001. This tests the choice of expansion point. It is separate from fitting the parallax ellipse itself.

## 中文摘要

**第六版 · [论文与附录全文](output/pdf/Letter.pdf) · [附录 A–E 单独阅读版](output/pdf/Appendices.pdf) · [下载配套数据](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Supporting_data.zip) · [数据表说明](support/README.md)**

由于 Gaia 的太阳相角近乎恒定，将每个历元的视差位移在天球切平面内旋转 90° 后，所得位移在扫描方向上的投影几乎不变。因此，即使已经拟合视差，沿扫描方向的系统偏移仍能模拟周期为一年的轨道。第六版用各次观测的负跨扫描视差因子直接检验了这一预测。在 G < 5、周期为 310 至 410 天的 49 个系统中，位移符号与恒定偏移检验全部一致，加权余弦的变化均小于 0.002。

附录 A 推导第二个周年椭圆和加权投影，B 说明样本选择及缺失观测的影响，C 检验选择效应，D 比较不同零点处理下的注入恢复率，E 给出鲸鱼座 τ 星和 HD 33564 的 Gaia、Hipparcos 与视向速度联合拟合。附录已编入论文。单独阅读版保留原文页码及参考文献。

配套压缩包含 11 张数据表、字段说明和独立核验脚本。解压后进入 `Gaia_AL_support`，运行 `python3 check_data.py` 即可复核 29/31、模拟分母、注入恢复率和联合拟合结果。安装 NumPy 后加上 `--projection`，还可从 59 次观测重算加权余弦、考虑定标不确定度的轨道振幅和视向速度散布下限。

这项研究用统一的九个星等分箱和观测覆盖条件，比较了 1,592 颗参照星与 3,123 个已公布的 Gaia DR4 轨道解。对于 G < 4 且周期在 310 至 410 天的 31 个轨道，29 个轨道的位移符号与参照星的负沿扫描偏移一致，27 个轨道的绕行方向符合几何预期，25 个同时满足这两个条件。对于 4 ≤ G < 5 的恒星，参照星的偏移中位数转为正值，但 18 个近周年轨道中正负符号各占一半。

图 2d 按轨道半长轴与其形式误差之比 Q 比较位移符号。在 G < 4 的近周年轨道中，Q < 5 的 26 个全部符合预期，Q ≥ 5 的 5 个中有 3 个符合预期。相邻周期区间没有 Q < 5 的对照星。采用随机取向的注入轨道时，在模拟搜索筛选出的近周年峰中，无偏移、加入参照星预测偏移和反转偏移符号三种情形下，符合原预测方向的比例分别为 50.0%、94.7% 和 5.2%。[模拟](extension/Selection.md)检验了偏移机制，不能据此估计星表中的假阳性率。

图 1c 以鲸鱼座 τ 星的 59 次观测为例。拟合五个天测参数后，对于 K26 报告的 385.2 天圆轨道，自由拟合沿扫描方向的恒定偏移会吸收剩余轨道信号功率的 57.7%。保持周期和观测权重不变，只改变轨道取向和相位，这一比例最高可达 93.3%。独立视向速度观测也不支持已公布轨道所对应的暗伴星解释。

在 G < 4 的近周年轨道注入实验中，自由拟合偏移时的恢复率为 11.6%，采用以参照星偏移中位数为中心的高斯先验后升至 14.8%，同宽的零均值先验给出 14.6%。采用更严格的阈值后，中位数先验相对自由拟合的优势仅为 0.02 个百分点。建议同时报告加入沿扫描零点前后的结果。在独立恒星上验证校正及其不确定度，并用同样宽度的零均值先验作对照。不能把高重叠程度直接当作轨道虚假的概率。详见[论文](output/pdf/Letter.pdf)、[算法及示例](community/README.md)和[注入恢复检验](extension/README.md)。

**复现第 7.1 节。** [下载离线示例](https://raw.githubusercontent.com/phillippro/Gaia-DR4/main/tau-ceti/apjl_followup/annual-orbits/output/Gaia_AL_quickstart.zip)，解压后进入 `Gaia_AL_quickstart`，运行 `python3 community/quickstart.py`。若要检查双门控模拟数据的校正值和完整协方差，可运行 `python3 community/quickstart.py --demo-dir example`。请勿将模拟先验套用到实测目标。
