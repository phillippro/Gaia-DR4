# Does a concentration of giant companions follow the water snow line?

**Research handoff for the postdoctoral investigator, 24 December 2026**

Please begin with the [15-page research plan](output/pdf/Snowline_research_plan.pdf). The goal is to decide whether an excess follows a physically predicted radius after accounting for the common period peak, stellar demographics and survey selection. Establish the power of the test before interpreting a weak trend. A defensible limit on the amplitude of an additional peak would be a useful result.

For the first meeting, bring the verified target counts, the status of the 56 stars needing review, one worked example of a repeated observation and a plot of the RV and Gaia windows by stellar mass. For the next review, compare RV, astrometric and joint predictions for the five benchmark systems. The [proposed protocol](PROTOCOL.md) records the choices to settle before using any new programme as a confirmation sample.

The [seven-page working paper](output/pdf/Snowline_paper.pdf) reports the exploratory measurements and specifies the proposed analysis. Edit [its LaTeX source](Snowline_paper.tex) directly. The [research plan source](Research_plan.md) is also editable.

## Verify the handoff offline

From the folder containing this file, run the following with Python 3.9 or newer.

```sh
python3 -B tools/verify.py
```

The check verifies release digests when available, rebuilds the pilot tables in temporary storage, checks the Gaia arithmetic, regenerates seven worklists and the two trial tables, and runs both test suites. It leaves observations untouched. The original catalogue searches, orbit fits and Gaia injection runs are outside this quick verification. The local research checkout keeps `rv_feasibility` beside `postdoc`. The extracted package places `rv_feasibility` inside the handoff folder.

| Open this first | What it contains |
|---|---|
| [Joint targets](worklists/joint.tsv) | 490 paired schedules with instrument counts, HIP, Gaia EDR3 and DR4 IDs, and stellar mass uncertainties. No published planet labels. |
| [Targets needing review](worklists/review.tsv) | 53 uncertain matches and three short or empty Gaia series. Keep each target in the accounting. |
| [Same-time observations](worklists/same_time_rv.tsv) | Original row IDs, values and repeat flags for 511 records. No automatic deletion. |
| [Five benchmarks](worklists/benchmarks.tsv) and [27 trial stars](worklists/pilot27.tsv) | Specific orbital checks and a separate sample selected by mass and RV count. Both are for development. |
| [Time-window counts](worklists/windows.tsv) and [per-star schedules](worklists/sampling.tsv) | Full-period coverage and maximum phase gaps at five trial scales. |
| [Trial index](trial_inputs/case_index.tsv) | 2,160 proposed simulations. Keep the companion truth table out of blind search inputs. No fitted injection results are included. |
| [Background survey](background/Snowline_selection_EN.pdf) and [wide orbits](background/Outer_orbits_EN.pdf) | The Gaia analysis and ten targeted case studies. They share some stars with the RV survey. |

## Work with the data

Read `rv_feasibility/METHODS.md` for input releases, units, queries and caveats. Its `results/review.tsv` lists **42 trend hosts** for companion checks. It serves a different purpose from the 56-entry target review above. Under `rv_feasibility/inputs`, use `velocities.tsv.gz` for reported velocities, `transits.tsv` for reduced Gaia measurements, `motion.tsv` for HGCA and `stars.tsv` for the original 719-star roster. Use the exact keys in [the protocol](PROTOCOL.md). Import source and transit IDs as text. Archive measurements are public survey inputs and retain their original conventions.

The package does not include raw Hipparcos intermediate data, a validated joint search, joint completeness estimates or an independent confirmation survey. Obtain those before making the corresponding claims. Preserve an unmodified copy of this release. Record subsequent choices and runs in a separate versioned directory.

## Edit or render

The LaTeX manuscript is self-contained. Run `pdflatex Snowline_paper.tex` twice, or until cross-references settle. A standard TeX Live installation with New TX fonts suffices. The PDF brief was rendered from Markdown with `python3 -B tools/render.py --figures`, using ReportLab, the DejaVu fonts supplied by matplotlib and PyMuPDF. Only this optional rendering step needs those packages.

For the original astronomical sources, use the links in the report and manuscript and the [project snapshot](https://github.com/phillippro/Gaia-DR4/tree/276237137fd00f856f264c757869f0c2f315faac/gold/snowline). The snapshot predates this handoff. Retain credits to ESA/Gaia/DPAC, AIP, CLS, HGCA, OpenOrbit and the cited studies when using the data.
