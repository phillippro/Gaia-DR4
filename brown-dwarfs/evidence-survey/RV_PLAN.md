# Four measurements of HD 206893 B

**First establish whether a repeatable velocity of B is achievable.** The [two historical KPIC points](inputs/kpic_marks.csv) reconstructed from a published figure have approximate errors of 1,640 and 980 m/s. The proposed 150 m/s per visit is an ambitious performance target. At 500 m/s, even the four specific examples below trigger the test only 8–9% of the time. Check repeat exposures, independent spectral orders, telluric residuals, stellar leakage and line profiles before relying on the forecast.

### What the observations would test

Four [interacting configurations](results/example_span.csv) with a planet around A and a one-Jupiter-mass satellite around B fit the historical data closely and passed the longer numerical checks with a pericentre margin. They have a satellite period of 600 days, eccentricity between 0.75 and 0.80 and a nearly edge-on satellite orbit. Their [velocity amplitudes](results/rv_example_scale.csv) on B are much larger than those on A. These are examples selected from the fits. Their frequency among real systems is unknown.

Measure **the resolved velocity of B** in a consistent barycentric convention. Using the difference between B and A would put the unknown stellar reflex motion back into the measurement. The suggested midpoints at Paranal are hypothetical. Times are given to reproduce the calculation.

| Visit | UTC date | UTC time | Weight |
|---|---|---|---:|
| v₁ | 2027-04-29 | 09:11:36.960 | −1 |
| v₂ | 2027-10-02 | 01:41:36.960 | +1 |
| v₃ | 2028-04-28 | 09:11:36.960 | +0.86659911 |
| v₄ | 2028-10-25 | 00:56:36.960 | −0.86659911 |

Calculate **D = (v₂ − v₁) − 0.86659911 (v₄ − v₃)** in m/s. Subtraction within a season removes a constant offset for that season. Scaling by the ratio of elapsed times cancels a common linear drift. A change in calibration within either season can survive this subtraction. Use the actual barycentric midpoints and repeat the predictions if dates change. For unequal or correlated errors, propagate the full covariance through the weights and recalibrate the thresholds.

### How to interpret the result

Nine representative fits without a satellite predict D between −137 and −131 m/s. The four [selected solutions](results/rv_short_designs.csv) predict +982, −1,286, −1,263 and −1,276 m/s in case order 21, 24, 47 and 49. With independent Gaussian errors of 150 m/s per visit, D has a measurement error of 281 m/s. For this one test, flag **D below −857 or above +594 m/s**. We used [16,384 propagations](results/rv_short_cloud.csv) with and without an extra planet on A to set and check the boundaries. The largest predicted false-alarm probability across the validation fits is 0.98%. Those fits reuse the observations.

At this precision the [chance of flagging each example](results/rv_short_power.csv) is 91.7–93.7%. For a separate Kepler model with the same mass and period, [random orientations and phases](results/rv_short_orientation.csv) give only 22–24% at the three tested high eccentricities. A quiet result would therefore disfavor the four particular configurations while leaving many others open. An outlier calls for more dates to establish periodicity and independent checks of spectral variability and calibration.

### If the calibration can drift

A constant velocity offset in each season cancels. A changing offset within the season can bias D. If independent checks bound that remaining bias by H, move the lower boundary down by H and the upper boundary up by H. The bound is on **the combined velocity D**, in addition to the per-visit random error. For example, a maximum 50 m/s change within each season implies a bound of 93.3 m/s on D. Rounding this up to 100 m/s gives a useful planning case.

**Aim for 125 m/s random error per visit if the bias in D is bounded by 100 m/s.** The resulting thresholds are −836 and +574 m/s. The least favorable of the four examples still has 90.6% power, and the largest validation tail is 0.53%. At 150 m/s per visit with the same bias allowance, power falls to 74.8% for the weakest case. Establish the precision and calibration bound separately. No such bound has yet been demonstrated here.

[Explore the forecast](REPORT.html#velocity) · [Vary the bias allowance](REPORT.html#calibration) · [Precision targets](results/rv_short_precision.csv) · [Dates and fallback options](results/rv_short_dates.csv) · [All 315 choices](results/rv_short_ranks.csv) · [Validation by group](results/rv_short_tests.csv) · [Methods 129–131](METHODS.md)
