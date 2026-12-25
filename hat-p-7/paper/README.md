# Early Planet Loss and Hot Jupiter Survival in HAT-P-7-like Systems

**Working draft for scientific review · 25 December 2026**

[Read the manuscript](output/pdf/HAT-P-7-draft.pdf) · [Edit the LaTeX](manuscript.tex) · [Postdoctoral guide](../POSTDOC.md) · [Print the guide](output/pdf/HAT-P-7-postdoc.pdf) · [Technical report](../direct/output/pdf/HAT-P-7-direct.pdf)

The paper asks how adding a wide star changes the fate of a giant planet when the inner starting orbits are held fixed. The main outcome was hot Jupiter occupancy at 2 Myr. The clearest signal is a **secondary outcome**, early loss by disruption or escape. The simulations condition on an exploratory orbit library, fixed initial inclinations for b and c, a distribution of phases, a disruption boundary and specified tides. They give no new measurement of the observed system.

## Reproduce the manuscript results

From `hat-p-7/`, with Python 3.9 or later and assertions enabled, run these commands offline. They require only the Python standard library.

```bash
python3 paper/analysis/products.py
python3 -m unittest discover -s paper/analysis -q
```

The first command reads the [input manifest](generated/inputs.sha256), recomputes the quantities from the archived files and compares all 14 derived products, including the hashes. The code checks 480 pairs across five settings. The first four share 24 draws. The last uses 96 new draws from the same library. [paired.py](analysis/paired.py) and [products.py](analysis/products.py) implement this reduction independently of the original dynamics Python modules. It uses archived outcomes and event times. It does not integrate the trajectories anew.

For a separate reconstruction from lower-level records, use [direct/REPRODUCE.md](../direct/REPRODUCE.md) and [the data dictionary](../direct/DATA.md). The earliest design, subsequent numerical extensions and proposed next experiment are distinct.

- [Original direct protocol](../direct/protocol.md) and [new draws](../direct/replication.md)
- [Compact continuation](../direct/compact.md), [all-mass follow-up](../direct/retro.md), [stellar lag after entry](../direct/host.md) and [lag from initialization](../direct/from_start.md)
- [New study template](followup/protocol-template.md), [input inventory](followup/observations.tsv), [discrepancy log](followup/discrepancies.tsv)

## Read the evidence

In the tables, counts give **without / with B**. A positive change means a higher incidence with B. “Entry” records a first passage. “Occupancy” records whether b is a hot Jupiter at the specified age. “Loss” combines disruptions and escapes. Every counted escape is also a loss.

| Claim or display | Underlying evidence | Manuscript product |
| --- | --- | --- |
| Sample and initial geometry | [Baseline draws](../recheck/results/initial.tsv), [new draws](../direct/inputs/rep_ic.tsv) | [Orbit summaries](generated/architecture.tsv) |
| Direct bounds at 2 Myr | [Direct contrasts](../direct/results/contrasts.tsv) | [Bounds](generated/bounds.tex) |
| Full settings and initial stability | [Paired states](../direct/results/pairs_2myr.tsv), [stability inputs](../direct/results/stability_inputs.tsv) | [Effects](generated/paired.tsv), [strata](generated/strata.tsv), [matched figure](figures/matched.pdf) |
| Rare-event inference | [Validated status](../direct/results/agreement_outcomes.tsv) | [Conservative intervals](generated/discordance.tsv) |
| Outward escapes | [Terminal geometry](../direct/results/endpoint_checks.tsv), [sampled minimum separations](../direct/results/latest.tsv) | [Per-escape checks](generated/escapes.tsv) |
| Order of excitation | [Event times](../direct/results/order.tsv), [ordered paths](../direct/results/cascade.tsv) | [Chronology](figures/chronology.pdf) |
| Occupancy and tilt | [Census](../direct/results/census.tsv), [entrants](../direct/results/survivors.tsv) | [Histories](generated/lifetimes.tex), [period and tilt](figures/period-tilt.pdf) |
| Selected retrograde case | [Precision sweep](../direct/results/draw65.tsv), [saved states](../direct/results/host_states.tsv), [new starts](../direct/results/start_comparison.tsv) | [Lag experiment](figures/restart.pdf) |
| Conditional timing calculation | [Tidal model](../direct/decay.md), [force test](analysis/force_check.c) | [Synthetic rates and polar times](generated/forecast.tsv) |

### What changed in the manuscript reduction

The original archived tables use 50,000 seeded bootstrap replicates. The manuscript computes the full empirical distribution of the sum of resampled draws by integer convolution. All full-sample 2 Myr bootstrap limits for occupancy and loss agree with the original values. In the passing baseline subgroup, six of 14 draws have four extra losses each. Under resampling, the number of such draws follows a binomial distribution with 14 trials and probability 6/14. The cumulative probability up to two is 0.02481123. The 2.5th percentile is therefore three draws, giving 21.43 points. The seeded estimate selected two draws, giving 14.29 points. The same issue arises in this subgroup for weaker planetary tides. The original records remain unchanged.

The pass-minus-fail loss comparison resamples each stratum separately. It was chosen after examining the experiment. The stability cut is empirical and some inputs are outside its calibration range. A single new-sample survivor gives an unusually fragile bootstrap interval. The additional conservative calculation brackets both directions of discordance with simultaneous binomial bounds. It applies to the independent one-phase draws only. All intervals concern sampling given the model.

## Rebuild the paper and guide

From `hat-p-7/paper/` use a TeX distribution with pdfLaTeX, BibTeX and the standard AASTeX dependencies. The class is [AASTeX 7.0.2](https://journals.aas.org/aastex-package-for-manuscript-preparation/). A local installation works. Otherwise `--fetch` retrieves the official archive once and checks its SHA-256 before extracting the class and bibliography style in `work/aastex/`. The default build uses committed vector figures.

```bash
sh build.sh --fetch
sh build.sh
```

For all four figures and the printable guide, install the [rendering dependencies](requirements.txt) in a suitable environment and run the following. The checked build used Intel macOS, Python 3.9 and TeX Live 2018. Binary rendering can vary across environments.

```bash
python3 -m pip install -r requirements.txt
sh build.sh --figures --guide
python3 analysis/verify_documents.py
```

The document check inspects page counts, text margins, key values, guide targets, embedded file paths and DOI links for this draft. Update its expected values when the paper changes. To build an editable standalone source archive after `sh build.sh --fetch`, run `python3 analysis/source_archive.py`. It writes `output/HAT-P-7-LaTeX.zip` with the TeX source, figures, generated table fragments, reference data, compiled bibliography and unmodified AAS distribution. See `START.txt` in that archive. The ZIP is a local export.

Edit [the sections](sections/), [references](references.bib) and [POSTDOC.md](../POSTDOC.md). The [guide renderer](analysis/guide.py) reads the Markdown directly. After an intentional, reviewed data or method change use `python3 analysis/products.py --write`, inspect the changes under `generated/`, rebuild and verify the prose against the new records. Do not regenerate files to suppress an unexplained mismatch. The archived direct runs remain a separate reference.

[labels.py](analysis/labels.py) removes a solitary year suffix on output from the pinned bibliography style only when that year occurs once. The official style is untouched. The reserved address in the class-required author block is a placeholder. Replace the entire block when authorship is agreed. A qualified team must review and revise every scientific claim and confirm the [AAS guidance on AI use](https://journals.aas.org/author-llm-guidelines/) before any submission.

## Plan follow-up without launching jobs

From `hat-p-7/paper/` the following calculate design examples. Only the optional force check needs a C compiler and the source archives obtained with `python3 sources.py` in `../direct/`.

```bash
python3 followup/precision.py
python3 followup/cadence.py
sh check_force.sh
```

The default precision example uses discordance in the new sample for **all losses**. Redo the design calculations for rare capture or a different population. For a private timing schedule use `python3 followup/cadence.py schedule.tsv --accel-error 1` with columns `bjd_tdb` and `sigma_s`. The optional acceleration uncertainty is in m/s per year. The script assumes independent errors, projects out the epoch and linear period and treats acceleration as locally constant. It reads no timing residuals. A free acceleration leaves the intrinsic quadratic term unidentified. A realistic analysis needs a joint orbit and injection tests at the real cadence.

See [the postdoctoral guide](../POSTDOC.md) for scientific priorities and publication decisions. The previous campaign is complete. Nothing in this directory submits or schedules work.
