# Which component carries the long signal?

[Survey](README.md) · [Selected orbits](results/relative_shapes.csv) · [Component responses](results/pair_transfer.csv) · [Prediction results](results/attribution.csv) · [Methods](METHODS.md#locating-long-period-motion)

A signal in the separation of two stars could be caused by motion of either star. We therefore went back to the two original Gaia time series and tested which one could predict the observed changes in separation. **The signal in SDSS J1316+5735 comes primarily from the brighter star. The long features in J1726 and L 347−72 are concentrated on the faint sources.** For both faint sources the best unconstrained amplitude exceeds the adopted satellite limit.

The three systems below have separate Gaia DR4 identifiers. None appears as a formal Gaia resolved-pair solution in our query. The survey includes them on the basis of catalogue identifications and consistent motions under the adopted cuts. An individual Gaia source can still contain a close unresolved pair.

## Which relative peaks cross the search threshold?

Two of the 102 pairs cross the 1% common-score threshold under both noise laws in both the [circular](results/relative.csv) and [13-shape](results/relative_shapes.csv) comparisons. The same observations enter the two comparisons. **None of the 39 pairs with a formal Gaia solution crosses both thresholds** when the survey is restricted to them.

| System | Circular period | Grouped | Gaussian | Best of 13 shapes | Grouped | Gaussian |
|---|---:|---:|---:|---:|---:|---:|
| SDSS J1316+5735 | 1,900.06 d | 0.15% | 0.01% | 1,900.06 d | 0.03% | 0.02% |
| J1726 | 980.96 d | 0.21% | 0.01% | 966.98 d | 0.74% | 0.06% |
| 2M1633−6808 | 6.16 d | 4.22% | 0.22% | 6.16 d | 7.86% | 0.43% |
| L 347−72 | 448.88 d | 8.46% | 0.50% | 448.88 d | 17.13% | 1.07% |

The 13-shape search includes 12,029,758 combinations of pair, period, shape and phase. Its probabilities use the largest score across the full grid of each simulated survey. The grouped maximum reached the J1316 score in 2 of 9,999 trials and the J1726 score in 73. Adding one to the numerator and denominator gives 0.03% and 0.74%. For J1726, a Wilson interval for the underlying grouped exceedance rate is 0.58–0.92% at 95% confidence. This interval describes Monte Carlo uncertainty only.

An alternative test ranks each pair against its own simulations before correcting across pairs. For 13 shapes it gives 1.93% grouped and 0.99% Gaussian for J1316, and 0.96% and 0.99% for J1726. These results are close to the chosen threshold and sensitive to the method. A low false-alarm probability establishes neither the moving component nor its mass.

Open the [J1316](results/explorer.html#pair-1566378730380179712), [J1726](results/explorer.html#pair-4111704752338441856), [2M1633](results/explorer.html#pair-5809399363316630912) or [L 347−72](results/explorer.html#pair-6659099681507716736) measurements to compare each difference with the fitted orbit. Choose **Target** in the measurement selector to inspect the individual series.

## A check on observations omitted from the fit

For each system, we combined the visits to both stars to form groups separated by gaps longer than seven days. We removed each group in turn and fitted the two stars separately on their remaining observations. A free orbit on either star could take any of 13 shapes, with a period from 300 days to twice the observed span. Each fit selected its own period and sky motion without seeing the omitted measurements. These checks permit motion of binary scale.

The table gives the **sum of weighted squared errors** on the omitted differences. Lower is better. The baseline fits position, proper motion, parallax, colour, quadratic drift and any modelled catalogue orbit. In each of the last two columns we allow one additional orbit on just the indicated source. Compare columns within a row. The stars have different uncertainties.

| System | Matched visits | Groups | Baseline | Orbit on faint source | Orbit on brighter source |
|---|---:|---:|---:|---:|---:|
| SDSS J1316+5735 | 90 | 56 | 281.03 | 274.11 | **145.99** |
| J1726 | 46 | 25 | 659.36 | **242.75** | 663.70 |
| L 347−72 | 52 | 24 | 345.71 | **57.84** | 342.07 |

We also subtracted each orbit's predicted contribution to the omitted measurements, then refitted the original relative signal with free amplitude and orientation. Its **score** measures the remaining improvement at its selected period, eccentricity and phase. Larger values mean more coherent motion remains. The scores below are diagnostics using the original relative fits. They carry no new false-alarm calibration.

| System | Period tested | Before correction | Remove faint prediction | Remove brighter prediction |
|---|---:|---:|---:|---:|
| SDSS J1316+5735 | 1,900.06 d | 9.00 | 7.54 | **0.075** |
| J1726 | 966.98 d | 10.18 | **0.375** | 10.21 |
| L 347−72 | 448.88 d | 8.23 | **4.48** | 8.16 |

[Forecasts at each transit](results/attribution_visits.csv) · [Training orbits and edge flags](results/attribution_fits.csv)

## The M3 star in SDSS J1316+5735

The ultracool source is Gaia DR4 `1566378730380179712`, 43.03″ from the brighter `1566379112632896384`. The [UltracoolSheet](https://zenodo.org/records/15802304) lists L0, while [Baig et al., Table 5](https://arxiv.org/pdf/2408.07024#page=13) give M9 and M3. They flag the M3 star as anomalous in Gaia DR3, with a renormalised unit weight error (RUWE) of 6.87. In our DR4 archive response, `ucs_field3.csv`, the M3 star has RUWE 13.57 and the ultracool source 1.09. RUWE measures how poorly a single-source model describes the data. It cannot identify the cause.

The peak at the full time span has eccentricity 0.6 and an apparent semimajor axis of 4.34 mas. Assigning all of it to the ultracool object would suggest a dark companion of 10.99 Jupiter masses around an assumed 50 Jupiter mass host. **The two individual time series strongly disfavor that assignment.**

* In the faint-minus-bright difference, a displacement confined to the faint component would have responses of +1 and 0 in the two original series. Motion confined to the bright star would give 0 and −1. The measured responses are +0.24 ± 0.11 and −0.75 ± 0.10. These errors condition on the chosen waveform.
* At the same period, eccentricity and phase, fitting four free coefficients accounts for 9.3% of the faint component's weighted residual variation and 68.3% of the brighter star's. The original joint search that allows a satellite on the faint source selects **45.31 days** instead.
* Using only the other visits of the brighter star to predict its motion reduces the error on omitted differences by **48.1%**. Allowing motion on the ultracool object instead reduces it by **2.5%**. The extended fit to the bright source reaches the new upper period boundary of 3,800 days under either linear or quadratic drift. Neither search resolves the period.

Further monitoring could distinguish a long-period subsystem of the M3 star from astrometric bias. A faint-source satellite is a poor explanation of the dominant signal.

## Two signals on the faint sources

**2MASS J17264054−2237529.** At 966.98 days the relative displacement reaches the ceiling of 3.80 mas for the survey's catalogue parallax of 24.58 mas. Lifting the ceiling at the same period and shape gives 5.65 mas. Fitting the faint star's other visits predicts a **63.2%** reduction in error on the omitted groups. A fit to its brighter comparison source, including that source's previously identified 100.56-day orbit in the baseline, gives no such improvement. The host's nature is uncertain. Crowding and nearby light make a source-specific bias possible. [Individual tests](J1726.md)

**L 347−72 B.** This source is Gaia DR4 `6659099681507716736`, 5.88″ from `6659099681505711232`. The L2.4 classification in the [UCDC](https://arxiv.org/abs/2408.07024) traces to the [SPECULOOS list](https://arxiv.org/abs/2011.02069), which includes photometric classifications. We do not assume a spectroscopic confirmation. At 448.88 days and eccentricity 0.3 the limited fit reaches 3.59 mas. Freeing the amplitude and orientation gives 6.76 mas. The response to the limited displacement is 1.36 ± 0.26 on B and 0.005 ± 0.003 on the brighter primary. Allowing a long orbit on B reduces the error on omitted groups by **83.3%**. A simple [circular fit at the primary's distance](results/long_physics.csv) would imply about 28 Jupiter masses for a 50 Jupiter mass host. A close binary or measurement bias remains plausible. The nominal host mass is illustrative.

## Could a different host mass explain the fitted motion?

We allowed the host to have any mass, keeping the two satellite limits of 13 Jupiter masses and a 30% mass ratio. The permitted angular size peaks at a host mass of 43.33 Jupiter masses. The table compares that ceiling with the best freely fitted orbit at the same period, eccentricity and phase. All angles are in **milliarcseconds**. The last two columns show the smallest amplitude in a joint 95% region for all four sky coefficients, under each noise model.

| Source | Free fit | Largest permitted | Free fit after dropping one group | Gaussian lower edge | Grouped lower edge |
|---|---:|---:|---:|---:|---:|
| SDSS J1316+5735 | 4.343 | 5.418 | 3.65–5.28 | 1.759 | 1.951 |
| J1726 | 5.651 | 4.098 | 5.15–6.00 | 4.104 | 4.178 |
| L 347−72 B | 6.756 | 3.872 | 6.40–7.35 | 3.690 | 4.443 |

* **SDSS J1316+5735** illustrates the danger of using amplitude alone. The fitted orbit lies inside the permitted range, yet the brighter star carries most of the motion.
* **J1726** exceeds the envelope in all 25 group deletions. Explaining its full point estimate with a dark body of at most 13 Jupiter masses would require a host of at most 21.8 Jupiter masses and a mass ratio of at least 0.60. The Gaussian lower edge exceeds the maximum by only 0.005 mas using unrounded values. Raising the parallax by 0.031 mas would close that gap, well within the catalogue error. The grouped lower edge would require an increase of 0.478 mas. The brighter pair’s smaller orbital parallax instead lowers the ceiling to 3.806 mas.
* **L 347−72 B** exceeds the envelope in all 24 group deletions. The Gaussian region still admits a satellite-sized signal. The grouped region does not. Its peak already fails the full survey criterion.

These estimates condition on the chosen waveform, the parallax and the trend. The grouped calibration uses 9,999 resampled series for each of the 102 pairs. Neither region includes uncertainty from selecting the waveform. **The size comparison by itself cannot rule out a satellite.** [All sizes and deletion checks](results/pair_size.csv) · [Derivation](METHODS.md#how-uncertain-is-the-amplitude-of-a-matched-signal)

## Does a larger orbit predict the next set of measurements better?

We let each model choose the period, eccentricity, phase and sky projection again using only retained measurements. This time we searched the **differences directly** from 300 days to the full observing span. The earlier source-identification test fitted each star separately and extended the grid to twice that span. The two sets of losses answer different questions.

Here are the totals for **J1726**. Smaller numbers mean that the model predicted the omitted measurements better. The one and 13 Jupiter mass columns allow *up to* that mass around a 50 Jupiter mass host. The any-host column allows the full envelope under both mass restrictions. Losses are sums of squared errors weighted by inverse variance. They depend on the drift model and the omitted visits.

| Omission | Drift | No orbit | 1 Jupiter mass | 13 Jupiter masses | Any host | Unrestricted |
|---|---|---:|---:|---:|---:|---:|
| Each group | Linear | 617.8 | 613.0 | 239.7 | 212.3 | **138.0** |
| Each group | Quadratic | 833.0 | 816.8 | 315.4 | **277.4** | 312.0 |
| Each of five intervals | Linear | 707.3 | 725.4 | 420.5 | **387.6** | 691.7 |
| Each of five intervals | Quadratic | 1,686.1 | 1,677.7 | 1,086.7 | **1,030.1** | 12,226.9 |

**The measured displacement exceeds what a one-Jupiter-mass object could produce around the assumed host at these periods.** A one-Jupiter-mass ceiling reduces the error on omitted groups by only 0.8% or 1.9%. The any-host envelope improves it by 65.6% or 66.7%. The fit lands at that envelope in all 25 group deletions for each trend. With linear drift the 25 winning periods range from 1,187 to 1,439 days. With quadratic drift they range from 857 to 995 days. These periods depend on the baseline even with the same size restriction.

Freeing the amplitude helps the linear fit on individual groups. It hurts the quadratic fit in aggregate, even though 13 of the 25 groups favour the unrestricted model. On the longer gaps, omitting the first eight visits alone contributes 11,487 of the unrestricted quadratic total of 12,227. This is an unstable extrapolation of curvature and orbital motion.

For **L 347−72 B**, freeing the amplitude improves the error on single groups under both trends. For example, with quadratic drift the weighted loss falls from 117.0 to 57.6. The same unrestricted model predicts the five longer intervals worse than the baseline without an orbit. For **SDSS J1316+5735**, the any-host envelope and unrestricted fit predict the single groups identically under quadratic drift. The component attribution still favours the brighter star.

[All 18 comparisons](results/size_forecast.csv) · [All 1,230 fits](results/size_predictions.csv) · [Prediction method](METHODS.md#can-larger-orbits-predict-omitted-differences-better)

## Can we predict a later orbit?

Much less reliably. We repeated the test with **five longer consecutive intervals**, each containing about a fifth of the matched observing groups. With a linear baseline the preferred component in the first table still improves the omitted error in aggregate in all three systems. With quadratic drift the error rises in all three. The change is especially large for the M3 star. Its weighted squared error increases from 1,012 to 16,662 with the extra orbit and quadratic drift, whereas it falls from 5,950 to 208 with linear drift. A flexible trend and a partially sampled orbit can give unstable extrapolations. The single-group test mostly assesses interpolation.

This follow-up uses the same observations that identified the systems. It helps locate a displacement but supplies neither independent confirmation of an orbit nor a reliable ephemeris. The broader search and the formal Gaia subset have their own simulation thresholds. See the [matched-pair probabilities](results/relative_shapes.csv) and [formal-pair probabilities](results/relative_shapes_formal.csv).
