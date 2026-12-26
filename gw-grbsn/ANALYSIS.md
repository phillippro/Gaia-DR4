# What Gaia sampled near the reported optical peaks

**Finding.** Among the eight AGNs with at least one visit within 45 days of the optical peak, two clear a variability score of five. Both are sky-projected matches only. The clearest GRB result is a two-visit fading measurement at the position matched to GRB 171205A. Sparse sampling and uncertain identifications limit the physical interpretation.

## GRB-supernova candidates

The nine archived transits at three positions reduce to four visits. Fluxes include all light measured at each position. The nominal separations use the original search centres.

| Position | Separation | Transits | Days after trigger | Rest-frame days | Total G (mag) | BP−RP (mag) |
|---|---:|---:|---:|---:|---:|---:|
| SN 2016jca | 0.0281″ | 4 | 20.72 | 18.06 | 20.406 ± 0.017 | 0.619 ± 0.166 |
| SN 2017iuk | 0.6274″ | 2 | 27.13 | 26.16 | 18.632 ± 0.010 | 1.148 ± 0.092 |
| SN 2017iuk | 0.6274″ | 2 | 47.50 | 45.82 | 19.615 ± 0.013 | 1.157 ± 0.182 |
| SN 2018fip | 1.2342″ | 1 | 7.71 | 6.90 | 20.657 ± 0.053 | — |

**SN 2017iuk.** The [endpoint comparison](results/grb_changes.csv) gives ΔG = +0.983 ± 0.017 mag in 19.655 rest-frame days, or +0.0500 ± 0.0008 mag per rest-frame day averaged between visits. Δ(BP−RP) = +0.009 ± 0.204 mag is consistent with unchanged colour. Two visits cannot locate the maximum or determine a decay law. A constant host contribution would dilute the fading of a variable component. No host, afterglow, dust or passband corrections were applied.

**Astrometry matters.** The supplied archive contains separations but lacks Gaia coordinates. For each [literature position](data/grb_positions.csv) the [position table](results/position_checks.csv) gives bounds on the separation from Gaia by the triangle inequality. The bounds include half a unit in the last reported decimal place of the Gaia radius. They describe nominal geometry and omit positional uncertainties.

- The search centre for SN 2016jca matches the [VLA coordinates](https://gcn.nasa.gov/circulars/20313).
- The [VLBA coordinates for GRB 171205A](https://gcn.nasa.gov/circulars/22302) are 0.626″ from the input centre. The source could be about 0.002–1.253″ from that position. Similar radii alone cannot establish coincidence.
- For GRB 180728A, the [GROND position in the ESO release](https://www.eso.org/rm/api/v1/public/releaseDescriptions/248) and the [MASTER discovery position at TNS](https://www.wis-tns.org/object/2018fip) differ from the input by 1.342″ and 1.276″. One transit, missing colour and the positional ambiguity make this association provisional. A refresh records the actual Gaia coordinates and computes direct offsets for the selected sources. Inspect every cone candidate before revising an identification.

## AGN flare windows

The 12 AGNs are a subset of the 20 in [Veronesi, van Velzen & Rossi, Tables 1–3 and A1](https://arxiv.org/pdf/2405.05318). For those 12, the [pair list](data/agn_pairs.csv) records membership in the volume and sky-projection tables separately. The 12 volume pairs and 25 sky pairs overlap in 11 cases, giving 26 distinct pairs and 18 GW events. The Table 3 label GW190403_051529 is normalized to [GW190403_051519](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190403_051519/v1/) as in Table A1. The [GW table](results/gw_pairs.csv) keeps the original choice of trigger flagged and reports visits in the following 220 days for each possible pairing. Each AGN contributes once to the peak analysis.

| AGN | Peak visits | Largest score | Second score | Controls ≥ largest / sampled | Same visit count |
|---|---:|---:|---:|---:|---:|
| J1409 | 3 | 63.12 | 50.65 | 0/14 | 0/3 |
| J1636 | 3 | 9.60 | 4.06 | 0/13 | 0/6 |
| J1834 | 3 | 3.00 | 2.22 | 0/17 | 0/13 |
| J1249 | 1 | 2.84 | — | 0/16 | 0/5 |
| J2243 | 2 | 1.98 | 1.51 | 5/17 | 2/8 |
| J1817 | 3 | 0.28 | 0.16 | 7/17 | 3/3 |
| J2337 | 1 | 0.15 | — | 9/12 | 4/7 |
| J1524 | 2 | 0.00 | −0.24 | 15/16 | 6/6 |

J0534, J1204, J1543 and J1435 have no peak visits. A wider window cannot supply missing peak photometry. J1249 illustrates the distinction. Its only peak visit was 15.22 days before the reported peak. The score of 3.49 found in the 220-day GW190521 search occurred 134.13 days after that peak.

J1409 reached G = 18.181 ± 0.011 at +8.53 days relative to the reported optical maximum. Its [Gaia19bpt alert](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia19bpt/) also records brightening. On the later visits at +116.50 and +173.30 days it brightened again by 0.618 ± 0.053 mag. This exploratory difference was selected after inspecting the curve. J1636 crossed five only once. In [sensitivity tests](results/sensitivity.csv) with visit durations of 0.5, 1 and 2 days and windows of ±15, 30, 45 and 60 days, J1409 retains at least two visits above threshold and J1636 retains one. The sample was selected for known optical activity. The scores cannot measure GW association probabilities.

## Measurement and controls

1. Sort each target by MJD. Start a new visit when the next transit lies at least one day after the first transit in the current visit. Use the mean MJD and inverse-variance mean flux in each band. Multiply the standard error by the square root of the larger of unity and reduced χ². A visit captures short sequences without implying statistical independence.
2. Use the snapshot Vega zero points 25.623715, 25.331338 and 24.774657 for G, BP and RP. Convert positive flux F to magnitude with ZP − 2.5 log₁₀ F. Require flux/error ≥ 3 in each colour band. Formal magnitude errors use linear propagation and independent errors. Shared calibration uncertainty and correlations within visits are unmodelled. Rest-frame offsets divide the observer-frame offset by 1 + z.
3. Define the baseline from visits earlier than 120 days before the earliest listed trigger for each target. Require eight baseline visits. Let B be the median flux and S the larger of 1.4826 times the median absolute deviation and the median visit error. The score is (F − B) / √(S² + error²). This deliberately conservative scale can count some measurement scatter twice. It leaves baseline estimation uncertainty and temporal correlations unmodelled. A score of five is a screening threshold without a Gaussian significance interpretation.
4. The primary AGN window spans ±45 days around the published optical peak. For GRBs use days −1 to +120 after trigger and for AT2017gfo use −1 to +30. [Targets](results/targets.csv) separate missing matches, empty windows and measurements without baselines. [Visits](results/visits.csv) include offsets from the original trigger and peak. Blank fields indicate unavailable quantities.
5. Tile complete 90-day [controls](results/controls.csv) backwards from the baseline cutoff. Intervals include the lower endpoint and exclude the upper. Refit B and S without each tested interval. Compare maxima among sampled controls and separately among controls with the same number of visits. Different spacings, shared reference visits, AGN variability and the small number of windows limit inference. Zero exceedances give a rank, not a zero false-alarm probability.

## Simulated recovery

For each control window and each brightening A, add a Gaussian pulse to its measured visit fluxes. The peak increment is B × (10^(0.4 A) − 1), centred in the window. Its symmetric width is the target's tabulated optical rise time in observer days. This is a cadence experiment with fixed measurement errors, existing visits and real baseline fluctuations. It does not simulate the survey selection function or infer a transient rate.

| Peak brightening | ≥1 visit scoring at least 5 | ≥2 visits scoring at least 5 |
|---|---:|---:|
| 0 mag | 0/210 | 0/210 |
| 0.25 mag | 15/210 | 5/210 |
| 0.5 mag | 50/210 | 17/210 |
| 1 mag | 98/210 | 38/210 |
| 2 mag | 137/210 | 72/210 |

The primary grid has 182 sampled and 28 empty windows. Pooled rates weight each eligible window equally. Shifting the grid 45 days gives 100/205 and 36/205 at one magnitude. The grids overlap and must be kept separate. [Injection results](results/injections.csv) include rates conditional on at least one visit.

## Provenance and verification

- [Original upload](https://github.com/phillippro/Gaia-DR4/tree/9fda28b17432f8cd194fb0898c8d93c7a418a3fd/gw-grbsn) from `gaia-dr4-gw-grbsn.tar.gz`, SHA-256 `c7d64ad652dfe934660e00783fa925a42ad4d04e1343f1f10f4153395c8c6ee8`. Four original CSVs and the original PNG are unchanged. The archive attributes the data to ESA Gaia DR4. Raw DataLink responses were absent. The local replay cannot independently verify the search completeness or live schema.
- The replay uses the original target list, match metadata and rounded transit MJDs, fluxes and errors. It does not use the legacy excesses, overlapping control scores or empirical probabilities. The archived XP flags came from selective checks. A false flag can indicate an untested source.
- Tested on Python 3.9 with NumPy 1.24.4, pandas 2.3.3, requests 2.32.5 and Matplotlib 3.5.1. The [test suite](tests/) checks the original identifiers, control exclusions, missing baselines, injection recovery, fresh-run isolation and numerical reproduction. The online test uses simulated archive responses reconstructed from the distributed photometry.
