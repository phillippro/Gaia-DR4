# How the comparisons were made

The question is whether early signed radial velocities (RVs) plus a catalogue acceleration product constrain a Keplerian orbit well enough to forecast later, withheld observations. A separate question is how different two orbits can be while satisfying the same tests. The latter is a one-sided check. Finding two acceptable solutions demonstrates ambiguity within the model. Failing to find a second one cannot establish uniqueness.

## Samples and information available to each fit

The project crossmatch links Gaia DR3 single-lined spectroscopic binaries (SB1) and DR3 astrometric acceleration solutions to Gaia DR4 epoch products. Of 9,159 probable matches, 1,959 belong to the earlier study and 7,200 to the disjoint extension. The pre-existing primary-sample label requires a catalogue SB1 period of at least 365.25 days. This label selects targets. The epoch fit never uses the catalogue period value, a published spectroscopic curve or an independent orbit to seed the optimization, choose a pole or score a prediction. The samples are selected on catalogue information and availability, so the results cannot measure the frequency of companions or serve as a blind search for new binaries.

* The seven-parameter catalogue model adds two components of angular acceleration to five standard astrometric parameters. The nine-parameter model adds the two time derivatives of acceleration, also called jerk.
* RV-only fits use the signed velocity epochs. Tied fits connect the orbital RV amplitude and the photocentre motion at the same period, eccentricity, periastron and phase. They fit parallax and sky orientation using three or five catalogue constraints. The two standard position and two proper-motion coefficients do not enter as additional independent measurements.
* For nine-parameter targets, a second fit withholds both derivative measurements from the start, including during initialization. It keeps the **nine-column** astrometric design and the marginal covariance for parallax and the two accelerations. This masked control isolates the measured derivatives on the same stars. It does not emulate reselection into the seven-parameter catalogue.
* The project uses the signed single-source epoch velocity, positive formal error, a valid RV flag, finite data and the pre-existing exclusion of outlier codes 1, 4, 5, 6, 9, 11, 13 and 15. An error floor of 0.15 km/s is added in quadrature. The fitted RV zero point is profiled by weighted least squares. The secular drift uses the original proper motion and parallax. Secondary spectra, light ratios, correlated errors and additional companions can invalidate this model.

Time is in Julian years relative to J2017.5. The short training interval ends at J2017.4041495. Training needs 12 or more RVs, eight or more visit groups separated by gaps over five days and a span of at least 1.5 years. A seven-day gap precedes the holdout. The intermediate window runs from the start of that holdout through J2019.0. The final window starts seven days after J2019.0. The full holdout also contains dates between the two shorter windows. Short predictions keep their original offsets throughout. The separate long fits add RVs through J2019.0 and are compared to short fits only on later dates for prediction.

## Likelihood, sign and conditional orientations

The search covers 1–100 years, eccentricity up to 0.97 and positive parallax. Each orbit is projected onto the reconstructed commanded scan geometry and through the weighted astrometric design. The cost is the sum of squared RV residuals in units of their errors plus the Mahalanobis cost in the retained catalogue coordinates. With period P in years and RV amplitude K in km/s, the projected axis in au is

$$s = K P \sqrt{1-e^2}/(2\pi\,4.74047046).$$

At the nominal physical scale the sky axis a and parallax ϖ in mas satisfy $a\sin i = s\varpi$. This assumes that the photocentre follows the component producing the measured velocity. Increasing both the ascending node and periastron by π leaves the projected motion unchanged and reverses the signed orbital velocity. Refit the velocity offset when measuring the training penalty for that reversal. Changing only the node by π preserves velocity and reverses sky motion.

For the conditional inverse, keep the entire fitted signed RV curve and the first three **fitted** projections fixed, including their original residuals. If $z=\cos i$, the measurement equations have the form

$$(A+zB)(a\cos\Omega, a\sin\Omega, \varpi)^T = y.$$

The first three rows concern parallax and both acceleration coordinates. The original calculation eliminates parallax and solves a quartic, with and without removing the known root. The standalone [orbit_checks.py](orbit_checks.py) instead reconstructs the projected columns by bisection of Kepler's equation. It keeps the original measurement order, takes three scalar triple products and uses the stationary points of the squared constraint to partition the inclination range. It brackets zeros of the unsquared amplitude relation, recovers the axis and parallax, and checks physical bounds and closure. No saved solution is supplied as a root to this solver. These methods share the physical model. Near-singular or tangent solutions can still be missed. Match tolerances are 0.001° on the directed pole and 10⁻⁵ in each relative scale.

For covariance blocks $C_{11}$ (first three coordinates) and $C_{22}$ (derivatives), define $W=C_{21}C_{11}^{-1}$. The cost omitted by masking is the quadratic form in $r_2-Wr_1$ with covariance $C_{22}-WC_{12}$. This conditional cost can distinguish poles even when their first three projections and RV curves coincide. The full check also recomputes the cost directly from the complete covariance.

## Moving the velocity curve

Each nine-parameter fit serves as the centre of its own search. Use the same procedure with and without derivatives, keeping the input data separate. The principal budget allows a training cost at most nine above the returned point. One and 25 are sensitivity checks. These cutoffs have no calibrated coverage.

1. Search beyond 15° and 30° in coordinates rotated to the returned pole, and at periods below P/1.10 or above 1.10 P within the original period bounds. Use a 0.0001° angular guard and a 10⁻⁹ tolerance in log-period at the boundary.
2. Start at the corresponding conditional roots, points around the angular or period boundary, other hemispheres and candidates from a separate period, eccentricity and phase grid. Refine multiple basins. Challenge each constrained solution with the optima of the other regions for the same fit.
3. Retain the best point per nonempty restriction and rerun from these and the conditional roots without the restriction. Include every feasible saved point at its achieved cost. A boundary point demonstrates the reach of the fit. It may lie on a continuous family. An iteration stop alone does not demonstrate a separate optimum.
4. Recompute all saved costs using a separate Kepler bisection, the original covariance, a new nuisance offset calculation and independent angular separations. Also measure the diameter of the set within nine of the lowest cost found. A pair wider than 30° cannot fit inside any cone of radius 15°.
5. For the full model, score the returned point and each saved alternative within nine on the **same** later data. An alternative counts as passing only if that one orbit passes both channels. The count of passing pairs is a lower bound. The fraction passing for all sampled points can decrease with more searches.

The earlier seven-parameter search is staged. It includes fixed-curve roots, searched period alternatives and their orientations, reoptimized angular trials, and the remaining conditional roots of those trials. Once an orbit fails, adding another cannot restore an all-orbit pass. The final angular stage therefore covers the remaining candidates and a separate early-selected subset. A targeted pair search then asks whether two widely separated passing solutions exist among the survivors. It does not change the original screen. The two sample classes use different finite searches. Their all-orbit counts cannot be ranked as population recovery rates.

## How the photocentre assumption was tested

The additional scale search takes every full nine-parameter fit with no 15° pole or factor-1.10 period rival in the original budget of nine. Outcomes do not enter that selection. For the same velocities, stellar parallax and inclination, let the photocentre axis be a fraction η of the nominal one. Repeat the search at 1.00, 0.95 and 0.80 with the same initial solutions, adjusting their axes to preserve the starting velocities. Use ηϖ in the velocity link and divide the astrometric parallax column by η. Shift the log-parallax bounds consistently. This leaves the physical parallax and the observed covariance unchanged.

Keep the previously saved nominal points. Add unrestricted fits, constrained pole and period fits and their released solutions. Check the costs again with the physical parallax and independently projected velocities and positions. In the nested scale sets the main comparison uses nine above the original nominal fit. The second comparison uses nine above the lowest cost found across those scales, counting original points outside this allowance separately. An altered scale is a hypothetical sensitivity check. The data provide no independent light ratio here.

## Forecast scoring and uncertainty

A velocity test requires at least three epochs over 0.2 year. The full later astrometric test needs at least 13 scans over 1.5 years, adequate rank and residual degrees of freedom. The separate follow-up experiment uses intermediate scans to select among long-fit poles before testing on final scans. Its intermediate sky requirement is 13 scans over one year and its final sky requirement is ten over 0.2 year. Insufficient coverage excludes a star from that comparison.

The RV control is the weighted early constant plus secular motion. Sky comparisons project out position, linear motion, annual parallax and the available colour template from both data and model after the perspective correction. Errors are unweighted mean absolute errors (MAEs) in the original units after projection. The physical phase must beat the control by more than 10⁻⁶ km/s or 10⁻⁸ mas and rank among the best 12 of 128 uniform phase shifts. The rank includes the original phase and all errors up to 10⁻⁸ above its error. The nominal 512-grid test uses rank 51. Rank 48 matches 12/128 exactly. Joint success requires both channels to pass on the same orbit. Neither the rank nor this success criterion is a false-alarm probability.

The only prespecified primary contrast is RV alone versus the tied short fit on the seven-parameter extension. Further tests were designed in stages after prior summaries had been seen. Each paired binary change equals (gains − losses) divided by the paired denominator. The 95% limits are percentile limits of 20,000 multinomial draws over gain, loss and tie counts, equivalent to resampling stars in pairs. The generator seed is the sequence [927155, n, gains, losses]. Two-sided exact binomial tests condition on the discordances. MAE comparisons treat differences within 10⁻⁷ km/s as ties. There is no multiple-testing correction. These calculations omit common calibration errors, selection effects and uncertainty about the physical model.

Probability columns report two-sided exact tests. Very small probabilities can underflow a floating-point number. Below the normal double-precision range, the ordinary probability is blank. Use the base-10 logarithm in `log10_p` or `log10_mae_sign_p`. The offline checks independently reproduce the log probabilities by summing integer binomial coefficients.

## Reading the result tables

The tables under [results](results/) contain aggregate counts and diagnostics. `extension` and `earlier` never overlap. In binary contrasts `before` and `after` count the event. In the rival table the event is finding an alternative, so a negative change means fewer detected rivals. Gains and losses count changes of that event. The columns `gain`, `lo` and `hi` are fractions. Multiply by 100 for percentage points.

| File | Unit and interpretation |
|---|---|
| [coverage](results/coverage.csv) | Primary roster, training and test counts. Common requires intermediate and final RV coverage. |
| [rv](results/rv.csv) | Same-star binary RV contrasts. Later uses the full holdout. Both requires one model to pass in both time segments on their common sample. Top 5 and top 20 use ranks 6 and 25 of 128. Beat drops the rank requirement. |
| [errors](results/errors.csv) | Median RV MAEs in km/s. Median delta is the median of paired differences. Win means a smaller second error. |
| [channels](results/channels.csv) | Separate RV, sky and joint counts at rank 12. The paired columns refer to the nine-parameter masked and full fits. Masked all and any use only fixed-curve roots. |
| [seven](results/seven.csv) | Cumulative tests on both phase grids. Scale columns include available exact alternatives at relative scale changes up to 5, 10 or 20 percent. Pair counts use the nominal scale. Same RV keeps the signed curve fixed. |
| [late sky](results/late_sky.csv) | Long-fit joint passes before and after selecting a conditional pole on intermediate scans. |
| [resolution](results/resolution.csv) | Paired joint tests at ranks 12/128 (coarse), 48/512 (equal fraction) and 51/512 (fine). Each rule is applied separately. Point uses the returned orbit. All and any use fixed-curve roots for seven parameters and the full finite set within nine for nine parameters. A fine-only pass does not count as a pass on both grids. |
| [roots](results/roots.csv) | Agreement of the separate inclination bracket computation with the stored roots. Match counts are orientations. Warnings and changed angle decisions are stars. |
| [numerics](results/numerics.csv) | Training controls and absolute, relative and physical-axis closure errors. Trials count saved points, including coincident solutions. |
| [rivals](results/rivals.csv) | Per-star incidence in masked and full fits. Fixed uses conditional roots. Coarse uses the first starts. All pools saved points. Free uses released points below the iteration limit. Recentered requires both the returned and the rival to be within budget of the best. Diameter allows any pair. |
| [nine](results/nine.csv) | Joint forecasts for the full model. The fit and pass suffixes count stars whose returned point passes and which have at least one rival or at least one passing rival, respectively. All requires every saved point in budget to pass. Grids requires both resolutions, matched also imposes rank 48, and sense requires both signs to beat their reversals on the holdout. |
| [stability](results/stability.csv) | Short versus long fits on nine-parameter stars. Categories use the early 15° pole and 1.10 period tests. Unchanged joint requires a successful short joint forecast and subsequent movement below both thresholds. |
| [warnings](results/warnings.csv) | Movement counts within each early warning group and its complement. |
| [more RV](results/more_rv.csv) | Final-window RV outcomes for the short and long tied fits, including paired changes and MAEs. |
| [photocentre](results/photocentre.csv) | The nine-parameter group without an early rival. Each row includes the stated minimum scale and every higher scale tested. Changed counts stars with a rival at a reduced scale. New scale only requires no nominal rival after the extra search. Survives requires the returned point to remain in budget with no rival at the revised cost floor. |

The rivals table's unflagged subset excludes either original reconstruction flag. Its interior subset additionally removes either edge and any improvement above one in either search. In the stability tables, strict uses the full early fit only, excluding reconstruction flags, edges, improvements above one and reduced cost above two. An edge includes a period at or below 1.01 years or at least 99 years, eccentricity at least 0.95, or proximity to a parallax bound. Repeated and later fits share data. Agreement with a longer fit is a stability check, never an independent orbital validation.
