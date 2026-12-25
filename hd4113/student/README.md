# Can HD 4113 C drive Kozai–Lidov cycles in HD 4113 b?

**Working draft for student review · 25 December 2026**

[Read the Letter](HD4113_Letter.pdf) · [Three-page student guide](Student_guide.pdf) · [Notebook](guide/Investigate.ipynb) · [Research plan](guide/Research_plan.md) · [HARPS observing note](harps/HD4113_HARPS_forecast.pdf) · [Edit the LaTeX](paper/letter.tex) · [HD 4113 project](../README.md)

The planet has an eccentricity of 0.895. Can the imaged brown dwarf exchange enough angular momentum with the planet to explain it? Read [the dynamics tests](DYNAMICS.md) alongside Figure 3 and Table 2. We followed 19,200 joint orbital solutions per fit back for one million years. Sustained periapse libration occurs in 69.6% of H and 49.8% of L. Only 1.9% and 3.5% of the corresponding full samples reach eccentricity below 0.1 before integration ends. The origin of the eccentricity remains open.

The 2016 SPHERE exposures place the brown dwarf at almost the same separation in two reductions. The position angles differ by 3.39°. That difference matters because C moves only a few degrees on the sky over the current imaging baseline.

**First investigation.** Use the notebook to trace the planet’s eccentricity, inclination and periapse angle together. Change the stopping rule and time window. Explain why a high libration fraction can coexist with few low-eccentricity histories. Then check the east and north offsets in the notebook, reproduce the two July 2016 angles, then compare the SPHERE measurements with the orbit fitted without them. Bring one plot and a proposed revision to one sentence in the abstract. The [research plan](guide/Research_plan.md) describes an independent check with the contemporaneous IFS data.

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

## What could new HARPS velocities establish?

The [HARPS forecast](harps/README.md) tests whether four nights around the September 2027 periastron would help distinguish H and L. With a free instrument offset and the assumed noise, the expected timing uncertainty for H falls from 3.2 to 1.6 hours. The mutual inclination uncertainty stays near 16°. The velocities would refine the ephemeris but leave the Kozai–Lidov interpretation open. See the [proposed dates and predicted changes](harps/harps_2027.csv).

## Check the draft without downloading observations

From `hd4113/student`, run the following with Python 3.9 or later. This check uses only the standard library. Leave assertions enabled.

```sh
python3 analysis/tables.py
python3 analysis/kl_tables.py
python3 harps/verify.py
```

The first check reads the [reduced positions](data/sphere.tsv), [posterior summaries](results/posteriors.tsv), [predictions](results/predictions.tsv), [comparison statistics](results/values.json) and [run metadata](results/runs.json). The second verifies the dynamics counts, plotted tracks, direct comparisons and the dynamics block of Table 2. Together they check both tables and the numerical macros in the manuscript. Add `--write` to either table script to regenerate its TeX files. The third command checks the HARPS forecast against the orbital and dynamics results. The notebook uses Matplotlib and needs a local Python kernel.

To compile the paper, use a TeX installation with pdfLaTeX, BibTeX and the standard AASTeX dependencies. The first command below downloads and verifies the AAS 7.0.2 bundle if missing. Later builds can use the cached files. With the class and style already installed, use the second command alone.

```sh
sh paper/build.sh --fetch
sh paper/build.sh
```

This updates `HD4113_Letter.pdf`. For the guide, install Matplotlib and ReportLab and run `python3 guide/make_guide.py`. The manuscript still needs scientific review, contributor agreement, archive acknowledgments and a final bibliography check before submission.

## Recompute the posteriors from public inputs

Start in `hd4113/calibration` in a fresh checkout. Use a virtual environment, curl and a C++17 compiler. Allow about 400 MiB for initial downloads and several GiB for chains, pilot runs and temporary files. [The calibration guide](../calibration/inference/README.md) explains the archive queries and the scan-level Hipparcos correction.

```sh
python3 -m pip install -r dynamics/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
sh inference/build.sh
sh dynamics/build.sh
python3 coralie/published.py --fetch --imaging all
python3 coralie/published.py --sample --imaging all --workers 4
cd ../student
python3 analysis/kozai.py --workers 4
python3 analysis/kozai_sensitivity.py
python3 analysis/kozai_node.py
python3 analysis/kozai_examples.py
python3 analysis/build.py
python3 analysis/forecast.py --jd 2461632.8271896173
sh paper/build.sh --fetch
```

- Use `--imaging H`, `L`, `W` or `S` for a single fit. The default is L. With no `--fetch` or `--sample`, the runner verifies cached public inputs and likelihoods. The sampling command checks finished runs. Avoid concurrent writes to the same run directory.
- The public runner builds H and S from [reduced H2 astrometry](data/h2.json). It does not download detector frames. The [classical ADI check](../calibration/sphere/classical.py) needs the original ESO data and calibrations. The paper build keeps the supplied Figure 1 if its local image products are absent.
- The [dynamics workflow](DYNAMICS.md) uses a C compiler and REBOUND 4.6.0 as well as C++17. Its quick test uses only one state from each chain. The full dynamics calculation needs the four sets of compact draws. Keep the integration cache outside version control.
- `analysis/build.py` requires all four fits. It audits covariance matrices, geometry and saved draws, rewrites the numerical summaries and TeX fragments, and redraws the orbital figures. Work in a copy to preserve the reference results. `analysis/forecast.py` needs the H, L and W joint samples. The published summaries alone cannot propagate a new orbit prediction.
- Keep raw observations, archive caches and posterior draws in the ignored `calibration/work/` directory. The public workflow needs no supplementary velocity series.
