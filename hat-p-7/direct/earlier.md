# Recovering the earlier 1 Myr comparison

The [19 December report, pp. 13–16](../hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf#page=13) used a non-KPF orbit sample weighted by the imaging data. Its figure contains every recorded outcome. The underlying posterior, exact initial orbits and event histories are missing. The [192 labels](inputs/earlier_1myr.tsv) and [paired tests](results/earlier_contrasts.tsv) here recover what the figures show. The same draw and branch numbers identify different orbits in the current KPF experiment.

## Where did the excess early stops occur?

Counts are without B / with B. The groups use the initial pericentre of c. The earlier integrations ended at first entry or another stop, so the labels alone cannot establish a survivor count.

| Earlier experiment | Pairs | First hot-Jupiter orbit | Other early stop | Reached the time limit |
|---|---:|---:|---:|---:|
| Above 10 au | 56 | 0 / 3 | 0 / 15 | 56 / 38 |
| At or below 10 au | 40 | 3 / 0 | 36 / 36 | 1 / 4 |
| All | 96 | 3 / 3 | 36 / 51 | 57 / 42 |

The equal totals for first entry hide a change in which systems entered. B was present in all three entries from the wider group and absent in all three from the closer group. The paired difference was zero, with a 95% bootstrap interval from −6.25 to +6.25 percentage points. First entries involved only four distinct draws. The six entries were prograde in the original report.

All 15 additional early stops occurred in the wider group. With B, 24 of these 56 phases had inward crossings by c during the shared screening windows. Among those 24 were eight disruptions, one other encounter, four unbound exits relative to A at 100 au and two bound exits there. Three entered a hot-Jupiter orbit. Six reached 1 Myr, five in the screen and one under IAS15. Across all 96 pairs, the two-sided sign-flip probability for other stops was 0.0625. Each sign flip changes all four phases of one draw together.

## Comparison at the same age

The new [KPF baseline](results/contrasts.tsv) runs both branches from zero with spin tides and relativistic precession. Of 52 pairs initially above 10 au, zero entered a hot-Jupiter orbit by 1 Myr in either branch. By that age c had crossed inward in 28 runs with B and none without B. With B, 17 planets in this group crossed a disruption boundary and seven escaped from the stellar system. Without B, there were no losses in this group. Of the other 44 pairs, first entries numbered two without B and one with B.

In both experiments the excess of adverse outcomes arose when c began farther out. The earlier stop rule included a single excursion beyond 100 au. In the new experiment, [branch 99](results/wide_exits.tsv) returned from such an excursion and crossed a disruption boundary. Only a distant outward trajectory with positive energy relative to the stellar system can count as an escape here. Moreover, the earlier integration changed methods at selected thresholds. The [earlier report, p. 16](../hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf#page=16) records that only three of five selected entries recurred in runs started with IAS15. This selected check cannot correct the original rate. Different samples, sampling cadence and stopping rules prevent interpreting the change as an effect of KPF or a change in migration probability. No historical label contributes to the present 2 Myr result.

## Extraction and checks

1. [historical.py](historical.py) reads the two lossless raster images in the PDF directly. It checks the PDF and image digests. The names, colours and grid order come from the original [figure code](../hat-p-7-cascade/batch/figures.py). Exact colour runs locate 24 columns and eight rows in Figure 6. The interior of every cell must be uniform and match exactly one colour. The top four rows are phases 0–3 without B. The lower four have B. The script checks the six first-entry identifiers against the table on page 16.
2. The 14 tick labels of Figure 7 were transcribed in their plotted order. They give membership in the initially exterior group. The page 15 text supplies six draw IDs where c crossed 10 au in all four phases with B, and states that no control crossed. The script checks the positions of the corresponding markers relative to the dashed line. It infers no orbital elements, crossing times or distances from plotted positions.
3. The [earlier event definitions](../hat-p-7-cascade/batch/tidal.py) and [classification code](../hat-p-7-cascade/batch/analyse.py) determine the seven outcomes and the four classes counted as other stops. The checks verify totals, first-entry counts and paired tests against the printed values. The subgroup breakdown is an exploratory recomputation. There is no adjustment for multiple comparisons.
4. From this directory run `python historical.py --verify-figure` to verify the archived labels or `python historical.py --extract work/earlier.tsv` to read them to a fresh file. Figure extraction needs PyMuPDF. The table replay uses the supplied labels and only NumPy and pandas. The [file hashes](earlier.sha256) cover the PDF, original plotting and analysis code, and the extracted table.
