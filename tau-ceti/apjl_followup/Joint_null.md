# How often can a physical orbit match the τ Ceti peak?

This supplementary diagnostic uses the same median visits, external visit correction, Hipparcos 2007 intermediate data and HARPS plus Lick velocities as the primary circular joint search. The [design note](Joint_null_plan.md) records that we had seen the data. The results are conditional on the target, interval, reduction, noise model and weights. This is a simulation of an analysis procedure. It does not assign odds to a companion.

## Result on the 205 trial periods

The fitted data give 21.313619 at the refined peak (363.5773 days), 21.311149 on the grid (363.5 days) and 3.222029 at the reported 385.2 days. Across the 205 observed grid points, the largest difference between the explicit construction and the optimized physical gain is 0.000149. The count bounds below concern the simulated data.

| Sign changes | At least the refined gain | At least the grid gain | At 385.2 days alone |
|---|---:|---:|---:|
| All groups, primary | 1,740 | 1,740 | 7,283 |
| Velocity seasons only | 1,741 | 1,741 | 7,797 |
| All groups, leverage adjustment | 1,834 | 1,834–1,835 | 7,410 |

Every denominator is 9,999. For the primary search, the lower and upper counts agree. The conditional fraction is 17.4%, with roughly 0.38 percentage point of Monte Carlo standard error from generating a finite number of draws. The only undetermined comparison in the table is draw 8,334 for the leverage-adjusted, grid-maximum check. Its explicit orbit at 342 days gives 21.31047. This ambiguity cannot affect the primary result. At the fixed period the very common gains measure the flexibility of a circular physical fit. The separate direct comparison with the nominal 45.2 m/s orbit is much more constraining.

## What is randomized

We remove a separate five-parameter astrometric model in each mission and one velocity constant per instrument era. Within each of 9,999 draws, the null residuals receive independent random signs for 30 Gaia observing groups, 24 Hipparcos spacecraft orbits and 31 observing seasons in the ground data. All observations within a group share that sign. Both spectrographs share the same seasonal boundary near April 15. Dates, scanning directions, statistical weights, calibration, orbit grid and velocities used for the fit are otherwise fixed. Later ESPRESSO observations play no part.

The main test uses the original residuals (`groups`). Two sensitivity tests reuse the sign draws. In `fixed_sky` only velocities change. In `leverage` each residual is divided by $\sqrt{1-h_j}$ before signing, where $h_j$ is its diagonal leverage in that block's whitened null regression. This simple adjustment does not model full within-group covariance. All variants refit the nuisance terms. Each assumes that a group can be sign-reversed without changing its null distribution. Persistent seasonal errors, other planets, or correlations among groups can violate the assumption. The empirical residuals can themselves contain real signals.

For clarity, the statistic is the **decrease in weighted squared error** at a circular orbit, including a common orientation, sky scale and line-of-sight motion. This differs from the velocity-only test, which uses a fractional decrease on a finer period grid. Let $X$ be the whitened nuisance design, $R$ the orthogonal projector off $X$ and $D$ the whitened orbit design. With $B=RD$, the normal matrix is $B^\mathsf{T}B$. For a signed residual vector $y_*$ the cross term is $B^\mathsf{T}y_*=B^\mathsf{T}Ry_*$. This identity allows a single nuisance projection of the columns for all draws. The code tests it against explicit nuisance refits.

## Lower and upper counts

The measured 363.58-day peak was refined between grid points. We compare to this gain even in coarser searches on simulated data. Additional rows compare against the observed grid maximum and against the observed fixed 385.2-day fit alone. The latter allows arbitrary orientation, amplitude and phase at that period. It does not fix the K26 phase.

A circular orbit in three dimensions has cosine and sine displacement vectors of the same length and perpendicular to one another. Let $S$ have two rows, their respective sky projections, and let $z$ contain the two radial **displacement** coefficients. The corresponding radial velocity is proportional to $z_2\cos \phi-z_1\sin\phi$. In particular, the last two coefficients in `physical.py` must be reversed when building $z$. The physical constraint is

$$SS^\mathsf{T}+zz^\mathsf{T}=a^2 I.$$

At a given period the gain is a concave quadratic in these six unrestricted coordinates, separable between sky and radial terms. A feasible point is sufficient to prove that the constrained optimum reaches a threshold. To construct one, fit the velocity coefficients and separately fit a face-on sky circle in each sense of motion. Let $O$ be the orthogonal part of the circle and $c$ its fitted radius. Choose $t=\max(2c,\|z\|)$, $a=(t+\|z\|^2/t)/2$ and set

$$S=(a I-zz^\mathsf{T}/t)O.$$

Use zero if $t=0$. Multiplication verifies the physical constraint. We retain the better of the two gains. `joint_null.py` checks the constraint for every trial, tests the original angle convention, and recomputes the observed gains using the original data blocks. This construction is a lower bound on the maximum. It does not assume that the unrestricted sky and velocity fits define a physical orbit.

For an upper count, flatten $S$ row by row. The two orthogonal face-on subspaces have bases

$$F_h=2^{-1/2}\begin{pmatrix}1&0\\0&1\\0&-h\\h&0\end{pmatrix},\quad h=\pm1.$$

Write the flattened sky vector as $F_h f+F_{-h}v$, choosing the branch for which $\|f\|\geq\|v\|$. The difference of squared singular values of $S$ is $2\|f\|\,\|v\|$. The physical constraint therefore requires $2\|f\|\,\|v\|=\|z\|^2$. In particular, $\|v\|\leq\|z\|/\sqrt{2}$.

Let $D$ be the two-dimensional velocity normal matrix, $z_*$ the best unconstrained radial displacement, $U$ the fully relaxed gain and $T$ the threshold. If $U<T$ we can discard the trial. Otherwise $\|z\|\leq\|z_*\|+\sqrt{(U-T)/\lambda_{\min}(D)}$, giving an initial upper bound $u$ on $\|v\|$. For each branch, write $J,H$ for the dominant and cross blocks of the sky normal matrix, $f_*$ for the optimum at $v=0$, and $g$ for the resulting gain including the best velocities. Let $\beta$ be the weak-component cross term with the residuals at this optimum. Completing the square bounds the total gain above by

$$g+2\|\beta\|u-\lambda_{\min}(J)\|f-f_*+J^{-1}Hv\|^2-\lambda_{\min}(D)\|z-z_*\|^2.$$

The omitted quadratic in $v$ is nonpositive by the Schur complement. If $m=g+2\|\beta\|u-T$ is negative, this branch is impossible. Otherwise an improved upper radius is $R=\|z_*\|+\sqrt{\min(m,U-T)/\lambda_{\min}(D)}$. A lower limit on $\|f\|$ is $L=\|f_*\|-\|J^{-1}H\|u-\sqrt{m/\lambda_{\min}(J)}$. Replace $u$ by the minimum of its previous value, $R/\sqrt{2}$ and, when $L>0$, $R^2/(2L)$. Four passes tighten the bound. A draw is counted as possible if either branch survives at any tested period. A margin of $2\times10^{-8}$ in gain leaves close comparisons undecided.

The upper count applies only at the tested grid points. Refining a simulated peak between periods could increase the count. The lower count remains valid if additional trial periods are allowed at the same observed threshold. The bounds are numerical diagnostics in double precision. They are **not** confidence limits on a probability. The sign generator, sample variance and choice of experiment matter far more than the optimization tolerance.

## Files

* [Summary](out/joint_null.tsv) gives the scenario, threshold, number of tested periods, draw count, lower and upper counts, unresolved count and fractions.
* [Trial data](out/joint_null_trials.tsv) give the best explicit gain, its period, the explicit fixed-period gain and three feasibility flags per simulation. A true `possible_*` flag alone does not establish feasibility.
* [Observed profile](out/joint_null_profile.tsv) compares the optimized fit, the explicit feasible construction, the unrestricted solution, the velocity-only term and a direct check at each period.
* [Independent numerical checks](out/joint_null_checks.tsv) use [a second solver](joint_null_check.py) to recompute the nearest explicit trials above and below each threshold, at their selected periods. A 149,400-orientation grid with local refinement gave the same decisions in all 18 comparisons, with gain differences below 0.0000005. Some comparisons cover the same draw. For draw 8,334 the angular search also falls below the grid threshold. We retain the conservative interval above because a numerical search alone cannot rule out a better orbit.
* [Code](joint_null.py) runs after [the main search](tau_profile.py). Its internal tests include synthetic physical signals and explicit nuisance refits.
