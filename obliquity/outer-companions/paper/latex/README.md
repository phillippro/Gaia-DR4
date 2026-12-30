# Gaia DR4 Limits on Surviving Outer Giant Planets in Systems with Measured Stellar Obliquities

Research draft for author review, 30 December 2026. The main document is [source/obliquity.tex](source/obliquity.tex). The survey includes 262 stars, of which 74 have an absolute projected obliquity above 30°. The [electronic Table 3](results/tab3.txt) includes all 262, including nondetections.

## Typeset the paper

From this directory, run either or both commands.

```sh
sh build_article.sh
sh build_article.sh review
```

The first creates `output/pdf/Gaia_DR4_Obliquity.pdf`. The second adds line numbers and writes `output/pdf/Gaia_DR4_Obliquity_review.pdf`. Each compiles with pdfLaTeX, BibTeX and additional pdfLaTeX passes, with shell escape disabled. The builds keep their temporary files in separate subdirectories of `tmp/pdfs`.

For an editor, use `source` as the working directory. Set the main file to `obliquity.tex`, use pdfLaTeX and keep `figures` beside `source`. The package includes [bibliography entries](source/references.bib), a precompiled bibliography, generated table rows, four vector figures, and unmodified AASTeX 7.0.2 and v7 BibTeX style files. It also needs `booktabs`, `microtype` and the usual AASTeX dependencies. Preserve the original class and style notices. See the [AAS author resources](https://journals.aas.org/aastex-package-for-manuscript-preparation/) and the [LaTeX Project Public License](https://www.latex-project.org/lppl/).

## Check the scientific results

The two Python programs start from the supplied measurements and per-host simulation summaries. They run offline. They do not download Gaia data, redo the epoch fits, rerun injections or reproduce every secondary sensitivity test.

```sh
python3 -B checks/reproduce.py
python3 -B checks/refit.py
```

The reference run used CPython 3.9, NumPy 1.24.4 and SciPy 1.8.0. The code requires NumPy and SciPy. To check a single posterior use `python3 -B checks/refit.py --case main`. The other cases are `high_mass` and `no_background`. For numerical comparisons, limit the BLAS library to a single thread. Different releases of SciPy and numerical libraries can change the scrambled Sobol points or optimizer trajectory.

- [Count and geometry checks](checks/reproduce.py) reconstruct Table 1, the flag contrast, all six rows of Table 4, leave-one-out limits, transfer from quiet controls, the bounds for varying orientations and occurrence, and the mass-period grid bound. They also enumerate all 362,880 permutations of the nine orbit pairs and solve the stationary-spin cone condition. [Reference output](checks/counts.json)
- [Population refits](checks/refit.py) repeat the importance sampling in Section 5 and Appendix C. The three cases use 1–10 Jupiter masses, 3–10 Jupiter masses, and 1–10 Jupiter masses with no overriding source of motion. Reported triples give the 2.5th, 50th and 97.5th percentiles. The occurrence differences are in percentage points. The broad-component differences and rank correlations are dimensionless. [Reference output](checks/fits.json)

The 3–10 Jupiter-mass reference experiment predicts 29.79 flags if every high-angle star hosts such a planet. Given five flags, the one-sided 95% upper limit on a common occurrence probability is 0.328. Accounting for the finite number of simulations gives 0.362. Permitting twofold variation in occurrence and different 30° inclination mixtures at each star gives a conservative bound of 0.681. The 0.108 value in the parallax diagnostic illustrates selection bias and has no confidence interpretation.

## Tables and provenance

Read every Gaia identifier as a string. The CSV files use decimal points and include headers. The star identifiers are identical across the survey tables. The literature sample includes two systems outside the survey.

| File | Contents |
| --- | --- |
| [host_crossmatch.csv](results/host_crossmatch.csv) and [tab3.txt](results/tab3.txt) | Same 262 hosts and 36 fields at working precision and in fixed-width form. Column definitions and units appear in the fixed-width header. |
| [exclusions.csv](results/exclusions.csv) | The other 41 stars in the 303-star parent list, with reasons. Some fail more than one cut. |
| [exterior_planets.csv](results/exterior_planets.csv) | The 58 longer-period planets in the PSCompPars snapshot with measured periods. Includes orbital period in years, period ratio, mass or mass proxy in Jupiter masses, selection flags, discovery and measurement references. A period lower limit alone does not enter the counts. |
| [joint_orbits.csv](results/joint_orbits.csv) | Twelve literature matches. The nine with median outer mass below 13 Jupiter masses enter the primary rank test. Angles are in degrees, periods in days. The published minimum tilt and the minimum from the central inclinations are different statistics. |
| [recovery_counts.csv](results/recovery_counts.csv) | Numbers of trials (`n`) and flags (`k`) by mass range. For each host, sectors 0–11 divide the directed mutual inclination into 15° intervals. Sum sectors for the isotropic model and pool adjacent sectors for the 30° test. Additional high-angle rows use a Rayleigh disk of width 3° or a 70° cone. |
| [mass_period_counts.csv](results/mass_period_counts.csv) | Twelve cells per high-angle host with full period coverage. Mass edges are in Jupiter masses and period edges in years. The number of motion flags is `any` out of `n` trials. |
| [control_efficiencies.csv](results/control_efficiencies.csv) | The 3–10 Jupiter-mass recovery probability averaged over quiet field or transit controls for each of the 74 high-angle stars. We assign zero to targets without matches. |
| [model_inputs.csv](results/model_inputs.csv) | Standardized host predictors, multiplicity and missing-value indicators, probability of membership in the high-angle group, observed category and counts per response model. The columns ending in 0–3 correspond to no flag, narrow peak in the window, rounder peak in the window, and other nonannual motion. The null, thin disk and isotropic models are labeled `null`, `disk` and `main`. The suffix `3_10` selects the higher mass interval. |

The survey uses [Gaia DR4 epoch astrometry](https://gaia.aip.de/cms/data/gdr4/), [NASA Exoplanet Archive PS](https://doi.org/10.26133/NEA12) and [PSCompPars](https://doi.org/10.26133/NEA13), [TEPCat](https://www.astro.keele.ac.uk/jkt/tepcat/) and [SOCat](https://www.stellarobliquity.com/). The obliquity sample and planet inventory refer to the 28 December 2026 snapshot. The joint orbits use [Espinoza-Retamal et al., version 1, Table B2](https://arxiv.org/html/2612.06423v1) and include radial velocities. These external solutions and the Gaia-only fits share data. Retain the source attributions when using these tables.

For an integrity check of the extracted package, run `shasum -a 256 -c ARCHIVE.sha256` from this directory before editing. The manuscript is a working draft. It needs independent scientific review, confirmed author information, an updated Table 3 author line, approved acknowledgments and review of the AI disclosure before submission.
