# Searching for exomoons around brown dwarf companions with Gaia DR4, relative astrometry, and radial velocities

**Proposed journal · Astronomy & Astrophysics (A&A), regular article**  
**Status · Draft for discussion, 30 December 2026. No manuscript has been submitted.**

[Structured abstract](abstract.tex) · [Vector figure](output/pdf/diagnostics.pdf) · [LaTeX caption](figure.tex) · [Survey report](../evidence-survey/REPORT.md) · [Observational sources](../evidence-survey/SOURCES.md)

## What the paper can establish

A wobble in the separation between a star and a brown dwarf can come from either body. Gaia measures the motion of the star independently. That extra constraint can disfavor a stellar planet of the required size even when the observations give little support for adding a satellite. The existing data support a paper on how to distinguish those two questions. **No new satellite is securely detected.**

A&A published the [HD 206893 B candidate analysis by Kral et al. (2026)](https://doi.org/10.1051/0004-6361/202557127). The new contribution is to test which body could produce the displacement, quantify how the limits change with the available measurements, and show how an analogous ambiguity arises in resolved spectra. A regular article gives space for the competing models, correlated errors and tests on the same observations.

## Two tests that belong in the main text

[![HD 206893 B mass limits at 600 days change from 0.80 to 1.66 Jupiter masses when stellar Gaia astrometry is removed. CD−35 2722 B satellite Bayes factors range from 0.040 to 75.9 across spectral models.](diagnostics.png)](output/pdf/diagnostics.pdf)

**HD 206893 B.** The [56 stellar transits](../evidence-survey/provenance/gaia/206893_qc.csv) help constrain the size of a stellar reflex orbit. The middle row of panel (a) adds a 0.1 mas error shared within each GRAVITY night. The last row omits the absolute Gaia positions of A. Each fit allows one planet around A. The [conditional 99% limits](../evidence-survey/results/host_continuous.csv) apply separately at each tested period. At **277.59 days**, the upper limit is **1.46 Jupiter masses**, so a proposed 0.4-Jupiter-mass satellite remains viable. The tighter 600-day constraint assumes circular inner orbits. [Eccentric examples](../evidence-survey/results/example_span.csv) illustrate the dependence on that assumption.

**CD−35 2722 B.** A planet orbiting A cannot directly account for a short-period Doppler shift measured in B's spectrum. Changes in the shape of a line can imitate that shift. Panel (b) uses the [same 22 nights](../evidence-survey/results/cd_doppler_nights.csv) for all three [spectral models](../evidence-survey/results/cd_doppler.csv). The Bayes factors compare the presence and absence of a satellite after accounting for a possible stellar planet. The spectra overlap the [discovery observations](https://doi.org/10.1038/s41586-026-10751-w). These are alternative analyses of shared data, so multiplying the three factors would double-count evidence.

## Manuscript outline

| Section | Scientific question and evidence |
|---|---|
| Sample and measurements | Which components did Gaia measure? The [survey](../evidence-survey/results/overview.csv) covers 89 systems and 11,593 accepted transits. Both components have Gaia tracks in 69 systems. Explain the [86 ranked comparisons](../evidence-survey/results/overview_counts.csv) and the three cases assessed separately. |
| Host assignment | What happens when the same angular signal is assigned to either body? Show the sign of the stellar contribution in the [measurement equations](../evidence-survey/HOST_SUM.md). For HD 206893, the [matched comparison](../evidence-survey/results/matched_attribution.csv) favours B over A by a factor of 2.24 over the shared orbital range. |
| Evidence for another body | Is the extra orbit needed? With physical priors, the [HD 206893 satellite Bayes factor](../evidence-survey/results/sky_velocity.csv) is 0.962 against the known system and 0.991 when both hypotheses allow a stellar planet. Both are close to unity. |
| Robustness and follow-up | Show the two tests above, then distinguish [independent observations proposed for each candidate](../evidence-survey/observing-proposals/README.md) from existing measurements. Prioritise independent velocity and line-shape measurements of CD−35 2722 B and simultaneous astrometry of HD 206893 B and c. |
| Population sensitivity appendix | Of 59 systems with comparable injections, the [pilot](../evidence-survey/population/README.md) uses 22 selected systems. At 0.4 Jupiter masses and 277.59 days, the [95% upper bound](../evidence-survey/population/results/benchmark.csv) on occurrence is 94.1%, close to the 95% prior percentile. The sample provides little information at that scale. |

## Publication choices

Prepare the host comparison now. A discovery claim would require independent evidence of orbital motion. A stronger demographic study would require a defined parent catalogue, membership and multiplicity checks, and injections through the selection and noise-fitting steps.

[The Astronomical Journal and The Astrophysical Journal](https://journals.aas.org/scope-statements/) are alternatives if the emphasis changes. AJ fits an expanded observational survey with calibrated completeness. ApJ would suit a study that uses the constraints to test physical models of satellite formation.

## Reproduce and reuse

Run these commands from this directory in a checkout containing the adjacent survey. The first uses only the Python standard library. The second rebuilds the PDF and PNG from saved measurements with ReportLab and PyMuPDF. The figure script checks the quoted values against the underlying rows. It does not rerun the orbital fits.

```sh
python3 figure.py --check
python3 figure.py
```

The figure was tested with Python 3.9, ReportLab 5.0.1 and PyMuPDF 1.26.4. For the likelihood and injection tests, follow the [survey reproduction guide](../evidence-survey/REPRODUCTION.md).

For an [A&A manuscript](https://www.aanda.org/doc_journal/instructions/aadoc.pdf), load `graphicx`, include `\input{abstract}` before `\maketitle`, and place `\input{figure}` in the body. Supply author details separately. These two LaTeX files are components of the proposed article.
