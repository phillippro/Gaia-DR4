# Author review for The Astronomical Journal

**30 December 2026 · Working material for the prospective authors · No submission made**

[Read the draft](Gaia_DR4_Obliquity.pdf) · [Review with line numbers](Gaia_DR4_Obliquity_review.pdf) · [Public files](https://github.com/phillippro/Gaia-DR4/tree/a3d728b47c9095b747c0efdbd70f58cba528a1ab/obliquity/outer-companions/paper) · [Earlier extended draft](https://github.com/phillippro/Gaia-DR4/blob/325a4b0a905b23624d3025ec769789e842579be5/obliquity/outer-companions/paper/Gaia_DR4_Obliquity.pdf)

## Scientific contribution

How often do the outer planets invoked to tilt close-in orbits survive where Gaia could detect them? We selected 262 transiting systems by measured projected stellar obliquity and searched the Gaia DR4 visits of every host, including stars without a parallax in the consolidated catalogue. A parallax requirement would have removed all five astrometric signals in the high-obliquity group.

Injecting planets into the observed scans allows us to bound the frequency of survivors even when individual signals have ambiguous origins. For the 74 high-angle stars, a specified population of 3–10 Jupiter-mass planets with periods of 1.41–5.66 years and at least five times the inner period has a 95% occurrence limit of 33%. A model allowing twofold variation in occurrence and different mixtures of 30° inclination bands at each star weakens that bound to 68%. These results constrain theories that predict a detectable survivor. They leave open both the cause of the original misalignment and the sign of its association with present-day outer planets.

## Where to focus the scientific review

| Lines in the review PDF | Decision and evidence |
|---|---|
| [73–119](Gaia_DR4_Obliquity_review.pdf#page=2) and Table 5 | Check the angle adopted for TOI-1268 b. The 40° and 14° measurements put a flagged star in different groups. At a period ratio of at least five, the high-angle inventory has nine known planets in seven systems. Inspect the [planet references](latex/results/exterior_planets.csv) and [alternative sample choices in Table 5](Gaia_DR4_Obliquity_review.pdf#page=11). |
| [174–200](Gaia_DR4_Obliquity_review.pdf#page=3) | Inspect all five high-angle flags in the [motion plot](latex/figures/signals.pdf) and [Table 3](Gaia_DR4_Obliquity_review.pdf#page=5). HAT-P-7 alone peaks in the tested period interval and fails the stronger noise check. HAT-P-11 and WASP-8 have known exterior companions with longer periods. A flag alone has several possible explanations. |
| [231–306](Gaia_DR4_Obliquity_review.pdf#page=4) | Assess the common-rate assumption, log-uniform mass and period distributions, isotropic poles and eccentricities uniform from 0 to 0.7. With finite injection uncertainty the 33% limit becomes 36%. Hot-giant hosts alone give 65% under the reference model. Under the flexible orientation model the hot-giant data permit universal occurrence. See the [orientation calculations](latex/checks/reproduce.py) and [Appendix B](Gaia_DR4_Obliquity_review.pdf#page=12). |
| [346–376](Gaia_DR4_Obliquity_review.pdf#page=6) | Check how other sources of motion and the limited overlap in host properties affect the comparison. For 3–10 Jupiter masses the adjusted high-minus-lower median is −2.4 percentage points, with a central 95% credible interval of −11.6 to +12.7. The [refits](latex/checks/fits.json) report this contrast separately from the count limits. |
| [402–466](Gaia_DR4_Obliquity_review.pdf#page=7) | Verify the nine pairs whose outer companion has a median mass below 13 Jupiter masses in the [12 published orbit matches](latex/results/joint_orbits.csv) against [Table B2 in Espinoza-Retamal et al.](https://arxiv.org/html/2612.06423v1#A2.T2). Seven belong to the survey. The rank statistic uses published median minimum tilts. Unknown relative nodes permit any ordering of the true tilts. WASP-8’s 70.5° threshold assumes precession from alignment about a fixed outer pole and a stationary spin. |

## Before any submission

1. Have the prospective authors independently check the science, original references, wording and figures. Review the [AI disclosure](latex/source/credits.tex) against the [AAS guidance on supervision, originality and disclosure](https://journals.aas.org/author-llm-guidelines). The existing text is working material for that process.
2. Confirm names, author order, affiliations, contributions, correspondence, identifiers and funding. Set these in the [article](latex/source/obliquity.tex) and the author field in [electronic Table 3](latex/results/tab3.txt). Check the [AAS manuscript instructions](https://journals.aas.org/manuscript-preparation/) and [data guide](https://journals.aas.org/data-guide/).
3. Decide how to archive the full reduction and simulation code with permitted inputs. The [public package](Gaia_DR4_LaTeX.zip) starts from per-star summaries. The full visit reduction and injection pipeline are separate. Check reuse terms, supply retrieval instructions where appropriate and cite a versioned release.

## Verification of this revision

At [commit a3d728b](https://github.com/phillippro/Gaia-DR4/commit/a3d728b47c9095b747c0efdbd70f58cba528a1ab), both PDFs rebuilt byte for byte from a fresh extraction. The 43 archive entries matched the public source tree. The electronic tables cover 262 unique systems. The count checks reproduced 18 upper limits, and all three model refits matched the saved results. The [reproduction guide](latex/README.md) describes the inputs, dependencies and scope of these checks. To verify both PDFs and the ZIP from this directory, run `shasum -a 256 -c SHA256SUMS` with the [published checksums](SHA256SUMS).
