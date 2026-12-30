# Gaia DR4 limits on surviving outer giant planets in systems with measured stellar obliquities

Editable AASTeX research draft, 29 December 2026. This package contains the manuscript and its electronic Table 3. The accompanying analysis package contains the observations, simulations, interactive supplement and verification scripts. Tables 10 and 11 use the generated rows in `source/node_rows.tex` and `source/tess_rows.tex`, respectively. Appendix B allows host-specific orbital distributions. Appendix C derives the rank correlation implied by the full survey model. Appendix F covers the stellar rotation test. Appendix G explains the angular covariance estimate and Table 12 uses `source/moment_rows.tex`. Appendix H compares distinct pairs of transiting planets at nine additional hosts. Table 13 uses `source/shared_rows.tex`. The main file fixes the draft date so that later recompilations preserve it.

## Compile

In the directory containing this file, run

```sh
sh build_article.sh
```

The script creates `output/pdf/Gaia_DR4_Obliquity.pdf`. It uses pdfLaTeX, BibTeX, booktabs, microtype and the normal dependencies of AASTeX. It disables shell escape. An alternative for a LaTeX editor is to set the working directory to `source` and the main document to `obliquity.tex`. Use pdfLaTeX, BibTeX, then pdfLaTeX twice. Keep `figures` beside `source`. A compiled bibliography is provided for editors without BibTeX.

- `source/obliquity.tex` contains the title, abstract and ordered section inputs. Sections are separate UTF-8 text files.
- `source/references.bib` contains the bibliography. Update it and regenerate the bibliography when editing the citations.
- `source/*_rows.tex` contains generated table rows. The analysis package provides `scripts/article_tables.py` to rebuild these.
- `figures` contains six vector PDFs. Their numerical sources and plotting code are in the analysis package.
- `results/tab3.txt` is the fixed-width machine-readable table. `results/host_crossmatch.csv` supplies the same 262 rows and 36 fields at working precision. Import Gaia identifiers as text.
- `ARCHIVE.sha256` lists the distributed files and their hashes when this package is extracted separately.

## Before any submission

The author list, affiliations, correspondence, ORCIDs, contribution statement and funding need to be supplied and approved by the authors. Add matching names to the machine-readable table. Review the scientific choices and the AI-use paragraph in `source/credits.tex`. The draft reports conditional incidence limits and restricted dynamical tests. It makes no new planet confirmations or attribution of a causal fraction.

The AASTeX 7.0.2 class and the v7 BibTeX style are included unmodified from the [AAS author resources](https://journals.aas.org/aastex-package-for-manuscript-preparation/). The earlier v7 style avoids an isolated year suffix in this bibliography when processed with v7.1. Preserve the original notices. The AASTeX class is distributed under the [LaTeX Project Public License](https://www.latex-project.org/lppl/).
