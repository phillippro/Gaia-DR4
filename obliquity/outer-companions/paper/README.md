# Gaia DR4 Limits on Surviving Outer Giant Planets in Systems with Measured Stellar Obliquities

**Research draft for author review · 29 December 2026 · 34 pages**

[Read the PDF](Gaia_DR4_Obliquity.pdf) · [Download the LaTeX package](Gaia_DR4_LaTeX.zip?raw=true) · [Open the main LaTeX file](latex/source/obliquity.tex)

The paper tests whether systems with large projected stellar obliquities more often show evidence of outer companions and whether obliquity correlates with the tilt between the inner and outer orbits. The Gaia search covers 262 stars and uses no outer-orbit radial velocities. A separate comparison uses nine published orbit pairs. The astrometric signals have several possible origins, and unknown orbital nodes limit what we can infer about mutual inclinations.

## Electronic Table 3

[Fixed-width table with column descriptions](latex/results/tab3.txt) · [CSV at working precision](latex/results/host_crossmatch.csv)

Both files contain the 262 stars in the manuscript sample. Import Gaia source identifiers as text to preserve every digit. The [exploratory analysis](../README.md) starts with 303 hosts before the survey cuts.

## Rebuild the paper

From this directory in a clone of the repository, run

```sh
cd latex
sh build_article.sh
```

If you downloaded the ZIP, run `sh build_article.sh` inside the extracted folder. The script uses pdfLaTeX and BibTeX and writes `output/pdf/Gaia_DR4_Obliquity.pdf` there.

The [source package](latex/) includes the [figures](latex/figures/), [bibliography](latex/source/references.bib), [build instructions](latex/README.md) and [checksums](latex/ARCHIVE.sha256). It reproduces the typeset paper. The full survey simulations and analysis archive are separate.

Authorship, affiliations and funding details remain open for review before submission.
