# Editing the Type IIn Letter

This is discussion draft v3 of *How Fast Can a Dust Echo Brighten?* The main file is `main.tex`. The author line is a placeholder for the collaborators.

Open the source ZIP as a LaTeX project and choose pdfLaTeX. Keep `aastex702.cls`, `references.tex` and the four PDF figures in their existing locations. References are included directly. No BibTeX pass or shell escape is required.

For a local build, use `python3 -B build.py` from this directory with pdfLaTeX on the path. The script runs three passes, checks citations, references and overflow, and writes the Letter to `output/pdf/`. Alternatively, run `pdflatex -no-shell-escape main.tex` three times.

The separate analysis archive includes the plotting script, the supplied style module, input provenance, reduced data, numerical checks and a guide to the revisions. To change the underlying measurements, rebuild the figures in that project before updating the PDFs here.
