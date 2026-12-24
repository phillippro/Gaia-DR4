# Which way does HD 4113 C move?

**Working draft for student review · 24 December 2026**

[Read the Letter](HD4113_Letter.pdf) · [Two-page student guide](Student_guide.pdf) · [Notebook](guide/Investigate.ipynb) · [Research plan](guide/Research_plan.md) · [Edit the LaTeX](paper/letter.tex) · [HD 4113 project](../README.md)

The 2016 SPHERE exposures place the brown dwarf at almost the same separation in two reductions. The position angles differ by 3.39°. That difference matters because C moves only a few degrees on the sky over the current imaging baseline.

**First investigation.** Check the east and north offsets in the notebook, reproduce the two July 2016 angles, then compare the SPHERE measurements with the orbit fitted without them. Bring one plot and a proposed revision to one sentence in the abstract. The [research plan](guide/Research_plan.md) describes an independent check with the contemporaneous IFS data.

## Four fits to compare

| Fit | SPHERE input | Median inclination of C and central 68% interval | Question |
| --- | --- | --- | --- |
| H | Four remeasured H2 nights, 2016–2019 | 87.13° [86.52°, 87.73°] | Which direction does the remeasurement favor? |
| L | Published 2015 IFS YH and 2016 IRDIS H2 positions | 94.21° [93.42°, 95.01°] | What changes with a different set of early positions? |
| W | All SPHERE positions withheld | 86.35° [85.07°, 87.64°] | What do the other data predict for 2016? |
| S | H with only the 2016 position angle set to 41.3° | 89.51° [88.91°, 90.12°] | How much does that angle alone change the fit? |

All four fits share 459 public radial velocities, 97 calibrated Hipparcos-2 scans, 679 Gaia DR4 CCD measurements in 77 transits and two GRAVITY positions. S is an artificial perturbation. Keep the fits separate and never count multiple reductions of the same exposures as independent measurements.

Below 90°, the position angle of the outer orbit increases. W predicts **37.25°** in July 2016. The remeasured and published values are 37.91° and 41.30°. The angle substitution moves the median toward edge-on. Switching the full imaging set reverses the inferred direction. The cause of the discrepancy remains open. The [data notes](DATA.md) explain the uncertainty model and the distinction between sky motion and mutual inclination.

For 2027 August 15 at 07:50 UTC, the two median predictions H and L differ by **8.22 mas**. This is a forecast. An independently calibrated position would test the two solutions.

## Check the draft without downloading observations

From `hd4113/student`, run the following with Python 3.9 or later. This check uses only the standard library. Leave assertions enabled.

```sh
python3 analysis/tables.py
```

The check reads the [reduced positions](data/sphere.tsv), [posterior summaries](results/posteriors.tsv), [predictions](results/predictions.tsv), [comparison statistics](results/values.json) and [run metadata](results/runs.json). It verifies both draft tables and the numerical macros in the manuscript. Add `--write` to regenerate those TeX files. The notebook uses Matplotlib and needs a local Python kernel.

To compile the paper, use a TeX installation with pdfLaTeX, BibTeX and the standard AASTeX dependencies. The first command below downloads and verifies the AAS 7.0.2 bundle if missing. Later builds can use the cached files. With the class and style already installed, use the second command alone.

```sh
sh paper/build.sh --fetch
sh paper/build.sh
```

This updates `HD4113_Letter.pdf`. For the guide, install Matplotlib and ReportLab and run `python3 guide/make_guide.py`. The manuscript still needs scientific review, contributor agreement, archive acknowledgments and a final bibliography check before submission.

## Recompute the posteriors from public inputs

Start in `hd4113/calibration` in a fresh checkout. Use a virtual environment, curl and a C++17 compiler. Allow about 400 MiB for initial downloads and several GiB for chains, pilot runs and temporary files. [The calibration guide](../calibration/inference/README.md) explains the archive queries and the scan-level Hipparcos correction.

```sh
python3 -m pip install -r posterior/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
sh inference/build.sh
python3 coralie/published.py --fetch --imaging all
python3 coralie/published.py --sample --imaging all --workers 4
cd ../student
python3 analysis/build.py
python3 analysis/forecast.py --jd 2461632.8271896173
sh paper/build.sh --fetch
```

- Use `--imaging H`, `L`, `W` or `S` for a single fit. The default is L. With no `--fetch` or `--sample`, the runner verifies cached public inputs and likelihoods. The sampling command checks finished runs. Avoid concurrent writes to the same run directory.
- The public runner builds H and S from [reduced H2 astrometry](data/h2.json). It does not download detector frames. The [classical ADI check](../calibration/sphere/classical.py) needs the original ESO data and calibrations. The paper build keeps the supplied Figure 1 if its local image products are absent.
- `analysis/build.py` requires all four fits. It audits covariance matrices, geometry and saved draws, rewrites the numerical summaries and TeX fragments, and redraws the orbital figures. Work in a copy to preserve the reference results. `analysis/forecast.py` needs the H, L and W joint samples. The published summaries alone cannot propagate a new orbit prediction.
- Keep raw observations, archive caches and posterior draws in the ignored `calibration/work/` directory. The public workflow needs no supplementary velocity series.
