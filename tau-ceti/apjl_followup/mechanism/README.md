# τ Ceti and the origin of a Gaia along-scan offset

Research draft · 28 December 2026

**What the data show.** At fixed Gate 4 and with the saturation indicator set, the dependence of the residual position on magnitude differs between the two telescopes, even on the same physical CCDs. The measured shape of bright images and the mask experiments support sensitivity to which parts of the profile constrain the fit. The cause of the common offset remains unidentified. The mask response itself has the wrong sign for τ Ceti. The public per-image data do not provide the precise per-sample decisions, contemporaneous internal image models or a counterfactual global astrometric solution.

Read the [instrument study](paper/Origin.pdf), especially the summary and the pages on masks, noise and prediction. The [latest Letter](../Letter.pdf) extends the [instrument-stage draft](paper/Letter.pdf) to additional reference samples. Open [Explore.html](Explore.html) in a browser for 28 pairs of real images, 59 visits and seven astrometric comparisons. Its numerical data are embedded. Hover on the pixels and points. The exact relative placement of two exposures in their windows has no absolute astrometric meaning.

## Check the repository tables offline

Before rerunning, verify the [file inventory](SHA256SUMS) with `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux.

From `tau-ceti/apjl_followup/mechanism`, install the [parent dependencies](../requirements.txt) and run `python3 audit.py --tables`. This uses the reduced measurements, independently fitted regressions, mask tests and prediction scores. Run `node check_viewer.js` to exercise the viewer. The two checks use the repository files. The original large CCD and image packets are not committed.

## Full instrument analysis with the original input archive

Keep the directory structure under the outer **tau-ceti** folder intact. Use an unpacked working copy. The separate offline instrument archive contains the observational inputs, the earlier reference reductions needed here, the analysis, the frozen protocol files, output tables, plots and manuscript sources. It does not require a Gaia account or an internet connection for replay.

From **tau-ceti/apjl_followup/mechanism**, with the numerical packages in **../requirements.txt** installed, use the following commands.

    python3 provenance.py
    python3 replay.py --check
    python3 replay.py --pdf

The first checks input hashes. The second also checks image packets and the packaged numerical tables, without needing intermediate arrays. The third rebuilds the science, the viewer, all new plots, runs the full numerical audit and compiles both PDFs three times with pdfLaTeX. Drop **--pdf** for the full analysis without TeX. Replay writes temporary arrays under **../tmp/cause/** and updates output tables, plots and local compiled documents. The original compressed image packets live in **../tmp/cause/images/**. Never clear that directory as though it were an expendable cache.

Use a modern TeX installation with AASTeX dependencies for compilation. The class is bundled in **paper/**. The commands in this section require the full input snapshot described by [inputs.json](inputs.json) and [images.json](images.json). The earlier four figure files in **paper/figures/** named geometry, census, calibration and joint are fixed inputs from the previous study. All additional figures are generated here. The full earlier census, orbit, velocity, joint-fit and injection workflows remain in the separate **Tau_Ceti_Revision_2026-12-28_Analysis.zip**. This package reruns the new instrument study, including the τ Ceti fixed-orbit tests. It does not rerun that larger parent project or the private ExoFit software.

The tested environment is CPython 3.9 on macOS, NumPy 1.24.4, SciPy 1.8.0, pandas 2.3.3 and Matplotlib 3.5.1. The driver limits numerical libraries to one thread. Do not use Python optimization flags that disable assertions. Numerical or rendering libraries on a different platform may change low-order digits. A full rebuild is substantially slower than the table check. For the optional viewer test, use **node check_viewer.js**. It exercises every image-pair and mask combination and all sky models at two display widths using a mock DOM. It also checks median model scale and held-out gains.

## How to interpret the results

* In the astrometric model, b is the arithmetic mean of the two field intercepts. The contrast d is following minus preceding. Each star also gets five fitted sky parameters. An intercept fitted without a contrast is a different estimate. τ Ceti gives b = −177 µas, d = +149 µas, or −166 µas in the single-intercept model.
* In the image experiment, the response is the fitted center using an estimated mask minus the center after enlarging that mask, on the very same image. It is positive toward increasing TDI sample. The mean of the two field medians for τ Ceti is +154 µas with the linearized fit, +184 µas after iteration on a common converged subset. This is a sensitivity to changing the mask. It has no sky zero point.
* Differential detector maps have had a mean removed in every transit. They are blind to a common along-scan shift, even when a trial reproduces the ordering of detectors. The coefficient of (g−4)² is a regression coefficient in µas per magnitude squared. It is neither a displacement at g = 4 nor a measured saturation fraction.
* The prediction from 391 separate stars changes the signed multiple of the fixed 385.2-day template from 0.793 to 0.299. The prediction uses field offsets and never uses the mask shifts as a correction. The original 58-star visit correction for the orbit census in the Letter is separate. A scale on a fixed template is not a mass estimate. Other periods, including a possible longer signal, are outside the scope of this instrumental test.
* The 199 earlier comparison stars within half a magnitude of τ Ceti favor the correction. In the next 160 stars at 4 ≤ G < 5 it improves on a global line but gives larger median absolute error in b than a zero prediction. The additional 48 stars were reserved after observing that limitation. They test a model based on information loss. Check all baselines in **data/information_tests.tsv** before applying a correction.
* The outcome at different magnitudes is a property of these samples. The position and precision of fitted offsets can also reflect companions, outliers, color, sky coverage and shared calibration. Intervals over stars, transits or groups do not encompass all shared systematic errors. Sensitivity tests are exploratory. The dated plans and hashes document the sequence of work and are not an external preregistration.

## Map of scripts and tables

| Question | Main code | Selected tables in data/ |
|---|---|---|
| Which observations were used? | windows.py, scans.py, provenance.py | stars, image_audit, images_per_star, comparison_sources |
| What survives holding the gate fixed? | levels.py, curves.py | levels, levels_summary, curvature_main, paired_transits, paired_stars |
| Does the magnitude model predict new stars? | external.py, reserve.py, test_information.py | held_summary, test_predictions, test_summary, fresh_fits, reserve_fits, information_tests |
| Is a CCD effect tied to a field? | focal.py, effects.py, phase_check.py | detector_maps, detector_tests, detector_transfer, effects, phase_refit |
| Do recorded profiles and coordinate conventions agree? | pixels.py, shape.py, mapping.py | shape_values, cap_curvature, coordinate_fits, example_windows |
| Can a model perturbation mimic a detector map? | masked.py, mask_test.py, replicate.py, attribution.py | mask_curvature, mask_matches, replication_tests, attribution_prediction |
| What does the clipping code reveal? | threshold.py, onset.py, edge.py, rank_change.py, flag_check.py | threshold_tests, onset, edge_results, rank_association, flag_counts, flag_tests |
| How much does widening the mask move the fitted center? | refit.py, boundary.py, independent_masks.py | refit_comparison, matched_coefficients, boundary_results, boundary_stars, boundary_transfer, independent_masks |
| How important are information loss and random crossings? | information.py, noise.py | information_curve, noise_summary, noise_curve |
| Which term changes the annual signal? | tau_model.py | tau_track, tau_effect, tau_uncertainty |
| Can the figures and viewer be regenerated? | charts.py, image_charts.py, mask_chart.py, information_chart.py, explore.py | example_windows, tau_track, tau_effect |
| What is checked independently? | audit.py, check_viewer.js | Robust fits, matched observations, 30 holdouts, fixed effects, image decoding, mask response, reserved data and score tables |

Table names above omit the **.tsv** extension. Source and transit identifiers are exact decimal strings. Read them as strings in spreadsheet software. Julian years in the visit tables use the origin stated in the generating code. The interactive display uses absolute Julian years. Gate 4 images used for forward trials are unbinned AF2–9 images. Gaia source and exposure membership for each packet, archive requests and checksums are stored in **images.json**, **inputs.json**, **data/comparison_sources.tsv**, **data/fresh.json** and **data/reserve.json**. The earlier input snapshot may be byte-different from a new archive response because row ordering can change.

## Corrections and provenance

**Unit correction.** The epoch-image sky value is a rate in electrons per physical pixel per second. Synthetic image experiments subtract the integrated background using 16 × 0.9828 ms for Gate 4 and the appropriate pixel binning. Early exploratory results treated the rate as a sample count. The marker for excess shared with both AL neighbors now gives detector rank correlations 0.379 and 0.197 at the nominal cap. These replace the provisional 0.355 and 0.309. The empirical threshold plus measured peak is a different perturbation and gives 0.284 in the second comparison. Direct astrometric measurements do not rely on this conversion.

For definitions and discussion, see the [Gaia DR4 epoch-image data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html), [exposure gates](https://gea.esac.esa.int/archive/documentation/GDR4/Introduction/chap_cu0int/cu0int_sec_mission/cu0int_ssec_spacecraft_intro.html), [profile calibration](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3pre/sec_cu3pre_cal/ssec_cu3pre_cal_psflsf.html), [image fitting](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3pre/sec_cu3pre_cal/ssec_cu3pre_cal_dipd.html), [Hernández et al.](https://arxiv.org/html/2612.03167v1#S3.SS4), [Rowell et al.](https://arxiv.org/html/2602.20906v1#S7.SS3) and [Kervella et al.](https://arxiv.org/html/2612.03619v2#S5.SS1).

Data from the ESA Gaia mission were processed by the Gaia Data Processing and Analysis Consortium. DPAC funding comes from national institutions, particularly those participating in the Gaia Multilateral Agreement. The anonymous manuscript records computational assistance and the acknowledgments for the parent study. This research draft has not been submitted and requires scientific review by its authors.
