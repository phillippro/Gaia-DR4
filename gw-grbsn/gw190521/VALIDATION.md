# Validation of the GW190521 working draft

These checks address reproducibility of the calculations for J1249+3449. They do not determine whether the flare and gravitational-wave event share a cause. The draft still requires independent scientific review.

## What was checked

| Test | Result in the reference environment |
| --- | --- |
| Standalone data and numerical suite | 78 tests passed using the distributed inputs. Checks include limiting cases, integration, receipt selection, sampling probabilities, source packaging and references. |
| Independent flux calculation | The standard-library calculation in SI units gives 37.873805 μJy from four peak and 59 reference r-band measurements. The point-lens bound at 10⁴⁸ erg s⁻¹ is 5.540237 μJy and the luminosity required for the central contrast is 2.18395 × 10⁵¹ erg s⁻¹. |
| Image selection and photometry | The [full image refit](checks/full_images.json) reproduced the decisions for 615 requested frames. Of 604 received, 491 passed selection (229 g, 230 r, 32 i). The other 113 failed the information-bit, seeing or comparison-star cuts. Eleven were unavailable. The largest absolute flux difference against the fitted input was below 10⁻⁹ μJy. |
| Photometric controls | The [stellar cross-convolution](checks/common_psf.csv), [injection](checks/common_psf_injections.csv), [peak-frame](checks/peak_frames.csv) and [airmass](checks/airmass.csv) checks were rerun on the contrast sample. |
| Image and physical analysis | After `quick --pdf`, all 88 compared result tables and 16 supporting files matched the reference bytes, as did the four figure PDFs. The timing tables in this run were supplied inputs. |
| Model reconstruction | All 26 reconstructed files matched the originals byte for byte. The [array ledger](checks/model_arrays.csv) independently confirmed all 330 uncompressed arrays, containing 29,205,334 entries in total. |
| Timing analysis | The `scores --pdf` run used the original exposure-time curves. Of the 88 compared result files, 86 matched byte for byte. One color statistic in [smooth_base.csv](results/smooth_base.csv) and three density or cumulative probability values in [density_smooth.csv](results/density_smooth.csv) differed by at most 10⁻¹³ in absolute value. All eight forecast rows, 16 supporting files, four figure PDFs and the layout text of both Letter PDFs matched. |
| Figures and Table 1 | [Plot checks](checks/figure_data.json) compare the data in all four ZIPs to the plotted values and the eight forecast rows to Table 1. |
| Calculator | 540 numerical cases, six rejected invalid inputs and 331 control scenarios in Node.js. This checks the calculation and control logic. |
| Manuscript | All 36 entries in [the citation ledger](checks/references.csv) agree with the in-text citation keys, bibliography years and links. The isolated [LaTeX archive](output/Gaia_GW190521_LaTeX.zip) rebuilt the 11-page and 15-page PDFs with matching layout text and no unresolved citations or references. |

The full image run used stored archive responses whose individual byte counts and SHA-256 digests matched [the receipts](results/origins.csv). A separate live spot check reproduced the CCD table, Gaia calibration and passband files, three ZTF filter curves, the historical SDSS spectrum and one ZTF science cutout. The Gaia epoch-photometry request returned HTTP 500 during this check. The two original J1249 Gaia tables are included and verified against the ledger. No live requests are made by the default tests.

## Recheck the distributed files

Run from the project directory in an unmodified checkout. See the [installation instructions](README.md#reproduce-the-analysis). Python 3.9, NumPy 1.24.4, SciPy 1.8.0, Matplotlib 3.5.1 and Astropy 6.0.1 were used on Intel macOS. The optional calculator checks require Node.js. Proof comparison requires Poppler's `pdftotext`.

```sh
python3 -I -S reproduce.py verify
python3 reproduce.py test
python3 -I -S src/limit.py --binary
python3 -I -S src/package_latex.py --verify
python3 src/check_figures.py
python3 -S src/check_calculator.py
node src/check_controls.js
```

For a different lens or luminosity, see `python3 -I -S src/limit.py --help`. The inputs to this calculation are [reduced ZTF measurements](data/reduction_forced.csv), [image checks](data/image_validation.csv), [settings](data/settings.json) and [responses](data/responses.csv).

## Compare a rerun

Keep the clean checkout for reference. In a second copy, run the [image and model commands](README.md#archive-inputs) appropriate to the files available. `bounds` recomputes the physical limits from reduced data, `quick` adds the contrast-image and instrument checks, `scores` recalculates timing predictions, and `replay` combines the last two. `resample` also replaces the model draws and is intended for a fresh working directory. Record which commands were used, since a file left unchanged can also match its reference.

Run this command **from the clean reference copy**, passing the path to the second project directory.

```sh
python3 -I -S src/compare_replay.py /path/to/rerun/gw190521 --proofs
```

Omit `--proofs` if the PDFs were not rebuilt. The comparison reports byte matches and numerical changes separately. It accepts differences in numeric table cells with absolute or relative tolerance 10⁻⁷. It checks identifiers, shapes and the typeset forecast table separately. Plot rendering, ZIP compression, timestamps and PDF metadata can depend on the environment. For proofs the comparison uses extracted text with page layout. The receipt ledger, sampling traces and the all-frame refit have their own checks.

## Sampling and limits of the comparison

The distributed particles retain 14 sequential Monte Carlo runs and 12 importance runs. The [model array ledger](checks/model_arrays.csv) gives the SHA-256 of each of the 330 uncompressed NumPy array files in the reference curve archives. After `src/restore_models.py`, run `python3 -I -S src/check_models.py` for a strict comparison, followed by `python3 reproduce.py test` for numerical and consistency checks on those curves. A different platform, NumPy header format or lens solver can change the bytes. Investigate differences before interpreting scores. The ledger does not measure integration error or convergence.

**Solver initialization.** When we reconstructed the curves with a fresh solver and skipped the pilot, only the first selected trajectory of each of the 12 importance runs differed from the reference. Across the 26 files, 1,202 of 29,205,334 array entries differed. All changes were in the `baseline` array, with a maximum absolute difference of 1.13 × 10⁻¹³. Propagating the differences through the calculation changed only 13 `cdf_relative_error` diagnostics in the importance scores, by less than 2.1 × 10⁻¹⁵. The forecast and typeset tables remained byte-identical.

The reconstruction repeats the final 16 coarse trajectories before the first fine evaluation. When resuming, it repeats the preceding 16 fine trajectories. A test that removed two cached blocks for seed 901 regenerated the original model file byte for byte. The startup and cache-resume test checks that the extra evaluations never enter the weighted sample.

Rebuilding curves from saved draws keeps the original Monte Carlo selection. A fresh sampling run uses the supplied proposals. Neither procedure reconstructs the upstream survey selection, and neither makes the withheld Gaia visit independent of earlier choices of models or target. The [methods](METHODS.md) describe priors, quadrature, calibration, sensitivity to faster quasar variability and additional restrictions on the thermal result.
