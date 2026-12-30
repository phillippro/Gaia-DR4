# Gaia DR4 Limits on Surviving Outer Giant Planets in Systems with Measured Stellar Obliquities

**Research draft for author review · 30 December 2026 · 16 pages**

[Read the paper](Gaia_DR4_Obliquity.pdf) · [Review with line numbers](Gaia_DR4_Obliquity_review.pdf) · [Download the source and calculations](Gaia_DR4_LaTeX.zip?raw=true) · [Main LaTeX file](latex/source/obliquity.tex)

[Author review guide](AJ_author_review.md) · [SHA-256 checksums for both PDFs and the ZIP](SHA256SUMS)

## What the survey finds

Five of 74 stars with projected obliquities above 30° in absolute value show nonannual astrometric motion. So do 11 of the other 188. The Gaia search uses no outer radial velocities. Such signals can have several origins.

For a specified population of 3–10 Jupiter-mass planets with periods of 1.41–5.66 years and at least five times the inner period, the survey gives a one-sided 95% upper limit of **33%** on common occurrence among the 74 high-angle hosts. The reference model assumes log-uniform masses and periods, isotropic poles and eccentricities uniform from 0 to 0.7. The limit rises to 65% for hot-giant hosts alone. A separate model allowing a factor of two variation in occurrence and different 30° inclination mixtures at each of the 74 stars gives a conservative bound of 68%.

The adjusted comparison permits either an excess or a deficit at high obliquity. In nine systems with published joint astrometric and radial-velocity orbits, the missing orbital nodes leave the true ordering of mutual inclinations undetermined. The survey cannot establish how many systems became misaligned through outer-planet perturbations.

## Inspect the data

- **Table 3** contains the [262 survey hosts](latex/results/host_crossmatch.csv) and a [fixed-width version with field definitions](latex/results/tab3.txt). Import Gaia identifiers as text.
- The [41 exclusions](latex/results/exclusions.csv) account for the remaining stars in the [303-host exploratory study](../README.md).
- The [58 known exterior planets](latex/results/exterior_planets.csv) include discovery and parameter references. Counting planets and counting their hosts give different totals.
- The [12 published orbit matches](latex/results/joint_orbits.csv) include the nine pairs with median outer mass below 13 Jupiter masses. Only seven of those nine belong to the main survey.

## Reproduce the results

The [source package](latex/) contains four vector figures, a bibliography and a guide to every data file. From this directory in a clone, run the commands below. If using the ZIP, start inside the extracted folder and skip the first line.

```sh
cd latex
sh build_article.sh
sh build_article.sh review
python3 -B checks/reproduce.py
python3 -B checks/refit.py
```

The first two scripts build the paper with pdfLaTeX and BibTeX. The [count and geometry checks](latex/checks/reproduce.py) and [population refits](latex/checks/refit.py) use NumPy and SciPy. They start from the measured and simulated summaries. The full visit reduction and injection pipeline are separate. See the [build notes and data dictionary](latex/README.md) for assumptions and reference outputs.

## Versions

The [34-page draft of 29 December](https://github.com/phillippro/Gaia-DR4/blob/325a4b0a905b23624d3025ec769789e842579be5/obliquity/outer-companions/paper/Gaia_DR4_Obliquity.pdf) and its [complete source](https://github.com/phillippro/Gaia-DR4/tree/325a4b0a905b23624d3025ec769789e842579be5/obliquity/outer-companions/paper/latex) retain the extended dynamical simulations, stellar rotation work and additional geometry tests. The shorter version focuses on the occurrence limits and the orbital information needed to test a tilt correlation.

This is an AI-assisted research draft prepared for consideration by the prospective authors. Authorship, scientific review and journal submission remain open.
