# Can the search favor one direction of displacement?

## What the observed stars tell us

A half turn on the sky leaves an orbit's period and semimajor axis unchanged and reverses its along-scan displacement at every observation. With the sign convention in Equation 2, positive weighted cosine means agreement with a negative along-scan offset. The comparison stars give a negative median in both bright bins, also when we omit the target's sky region.

Among the 31 published orbits with G < 4 and 310 ≤ P < 410 days, 29 have a positive cosine. In an exploratory split, all 26 with Q < 5 and three of five with Q ≥ 5 have a positive cosine. Q is the reported semimajor axis divided by its formal uncertainty. All eight bright orbits in the neighboring intervals have Q ≥ 5. Six have a positive cosine. There are no neighboring orbits at low Q for a matched comparison. Figure 2d shows each star. These counts use the original roster, including the previously restored 3.81 ≤ G < 4 stars.

The following exercise tests whether a simplified selection can produce a preferred sign when the noise distribution is symmetric. We already knew the observed signs when we wrote the [dated design](Selection_plan.md). Its hash is checked by the simulation. This is a retrospective sensitivity analysis.

## How to reproduce the control

Run `python3 -B extension/sign_selection.py` after the uniform analysis, or use `python3 -B reproduce.py --analysis-only --jobs 3` from the revision root. The simulation draws 4,096 realizations for each of the 31 observing schedules and each background. The seed is the pair 2026123004 and the integer source ID.

1. Fit the two positions, two proper motions, parallax, an AL constant and one scale for the published track to each star. Retain the observed visit times, relative errors and sky design. Rescale residuals by √[N/(N−7)] for N visits.
2. For the first background, independently change the sign of each group of residuals with probability one half. Gaps exceeding seven days separate groups. For the second, simulate Gaussian errors at the fitted residual scale with within-group correlation 0.5, keeping the original diagonal search weights. For the third, add an isotropically oriented orbit to the first background. Period is uniform over 210–510 days, eccentricity over 0–0.6 and angles over one cycle. Equal numbers use 0.5, 1, 1.5 and 2 times the rescaled weighted rms.
3. For each draw, reuse the same noise and any injected orbit at zero offset, at the comparison median predicted outside the target's sky region, and at its negative. Keep the direction for scoring fixed in all three cases. These are paired scenarios. They use 126,976 trials per row of the table.
4. Fit the sky terms again with a circular orbit at 210 through 509 days in one-day steps and at 365.25 days. Choose the minimum residual sum. The orbit model has five sky parameters, four linear orbital coefficients and the searched period. Require it to beat six nonorbital models by BIC, using a profiled common variance. These use sky terms alone, with acceleration, or with acceleration and jerk, each with and without the third scan-angle harmonic.
5. Require at least 21 visibility periods separated by gaps of at least four days, Q > 0.5 and frequency change below 0.0015 per day on adding the third harmonic. The parallax significance must exceed two. The astrometric mass function (365.25/P)²(a₀/ϖ)³ must be below 0.5 in solar units, with P in days. Add the refitted parallax increment to the single-source catalog value. Formal errors include a linearized period column and the estimated residual variance. The filters approximate [Sahlmann et al., Section 4.2](https://arxiv.org/pdf/2612.02820#page=6).
6. Among surviving maxima in the central period interval, count positive signs. Pool peaks, then separately average the star-level fractions for stars contributing at least one peak. These fractions condition on the fitted peak and all preceding cuts. They do not estimate a recovery probability.

## Selected peaks at 310 ≤ P < 410 days

| Background | Imposed offset | Contributing stars | Positive / selected | Pooled | By star |
|---|---|---:|---:|---:|---:|
| Resampled groups | Zero | 6 | 32 / 66 | 48.5% | 26.9% |
| Resampled groups | Predicted | 26 | 40,304 / 40,304 | 100.0% | 100.0% |
| Resampled groups | Reversed | 26 | 0 / 40,460 | 0.0% | 0.0% |
| Gaussian noise | Zero | 31 | 4,934 / 9,915 | 49.8% | 49.3% |
| Gaussian noise | Predicted | 31 | 61,770 / 62,161 | 99.4% | 98.7% |
| Gaussian noise | Reversed | 31 | 372 / 62,252 | 0.6% | 1.3% |
| Resampled groups plus orbit | Zero | 31 | 10,892 / 21,774 | 50.0% | 49.9% |
| Resampled groups plus orbit | Predicted | 31 | 53,252 / 56,228 | 94.7% | 89.2% |
| Resampled groups plus orbit | Reversed | 31 | 2,936 / 56,166 | 5.2% | 10.7% |

One observing schedule contributes 52 of the first row's 66 peaks. The Gaussian and injected-orbit rows are less sensitive to equal weighting by star. With zero imposed offset, before the parallax and mass cuts, there are 33 positive signs in 67 selected peaks for resampled groups, 5,745 in 11,498 for Gaussian noise and 11,405 in 22,795 for resampled groups plus orbits. Those two cuts can break sign symmetry. In these simulations, the pooled sign fractions remain close to half after adding them.

## What the test leaves open

The simulated searches condition on already published stars, the available scans and a symmetric noise model. The two noise backgrounds produce very different numbers of accepted peaks. The bias imposed in the shifted scenarios is an illustrative common value within each training bin. Real offsets can vary greatly. Shared calibration errors, asymmetric residuals, missing observation masks and the original source selection remain outside this calculation. A circular search over a limited interval also differs from the full catalog search. The exercise cannot assign a false-alarm probability to 29 of 31 or decide whether a particular orbit is physical.

The [per-star table](results/sign_trials.tsv) contains 279 rows across stars, backgrounds and offset choices. [Summary data](results/sign_selection.json) separate catalog counts from simulated fractions for both magnitude bins and their union. The keys `peaks`, `symmetric` and `year` refer to central peaks before filters, after sign-symmetric filters, and after all filters. The keys `short` and `long` cover both neighboring intervals, and `low` and `high` split the selected central peaks at Q = 5. The program cross-checks fitted signs, residual sums, sign reversal and formal errors against direct fits and finite differences. The verification script independently reassembles each summary from the per-star table.
