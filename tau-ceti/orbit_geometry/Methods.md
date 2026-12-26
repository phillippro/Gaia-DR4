# Methods for the orbit check

The [main study](../independent_validation/README.md) specifies the sample, perspective terms, signed along-scan convention and detector model. Its [data and references](../independent_validation/Sources.md) identify the inputs, archive requests and earlier versions. The [working supplement](Orbit_check.pdf) summarizes this analysis. The [orbit](Plan.md), [offset](Offset_plan.md), [mission](Mission_plan.md) and [simulation](Detection_plan.md) notes record the order of these exploratory decisions. Their local hashes check for changes to the text. We already knew the main results when planning the extension.

## What the observations measure

The parallax factor follows Gaia's actual observing geometry. Let $X_4$ contain the two position and two proper motion columns, $p$ the parallax factor and $M_4=I-X_4X_4^+$. A superscript $+$ denotes the least-squares pseudoinverse. At the 59 accepted transits of τ Ceti, parallax absorbs the following fraction of the power of a fixed orbit $t$ after fitting position and proper motion.

$$
f(t)=\frac{[(M_4p)^\top(M_4t)]^2}{\|M_4p\|^2\|M_4t\|^2}.
$$

A circular orbit of period $P$ uses four projected sinusoid columns $A(P)$. The largest possible overlap is $\|\mathop{\rm proj}_{M_4 A(P)} M_4p\|^2/\|M_4p\|^2$. Any real two-by-two coefficient matrix can be the projection of a circle with suitable radius, axial ratio, orientation, direction and phase. Singular values give the two apparent semiaxes. This statement concerns unrestricted geometry. The radial velocity condition below can reduce the overlap.

The reported geometry has $P=385.2$ d, reflex semimajor axis $\alpha=590$ µas, $i=48^\circ$, node $\Omega=60^\circ$ east of north and mean argument of latitude $u=311^\circ$ at J2017.5. See [Gaia Collaboration, Kervella et al., Table A.8](https://arxiv.org/pdf/2612.03619v2#page=35) and the [discussion of bright stars](https://arxiv.org/html/2612.03619v2#S5.SS1). The local reference parallax is 273.8097 mas. Times $t_j$ are in days from JD 2457936.875, and $b_j=2\pi t_j/P+u$. The stellar displacement in east and north is

$$
(E_j,N_j)=\alpha(\sin\Omega\cos b_j+\cos\Omega\cos i\sin b_j,\;
\cos\Omega\cos b_j-\sin\Omega\cos i\sin b_j).
$$

The along-scan projection multiplies these two coordinates by the archived east and north direction cosines and sums them. This convention was checked with ExoFit in the main study. The new calculation also reconstructs each track using vectors along the two ellipse axes. Its predictions are in [witnesses.tsv](witnesses.tsv).

## Held groups and the meaning of a lower bound

The error vector $r$ comes from the five-parameter prediction without an orbit. Each of the 30 groups of Gaia visits is omitted in turn, including from the initial astrometric-field CCD fit. The external calibration never uses τ Ceti. Let $X$ include the nuisance columns for the selected model. Define, separately for each withheld group $g$,

$$
(Lt)_g=t_g-X_g X_{-g}^+t_{-g}.
$$

For a track held fixed across groups the prediction error vector is $r-Lt$. The score is its RMS. Compare it with $\|r\|/\sqrt n$ for the same nuisance model and CCD reduction. All 59 visits have equal weight. The weighted reduction changes how CCDs are combined within each visit. In particular $r$ must come from the original training-only reduction. Using $Ly$ for a single all-data reduction $y$ need not reproduce $r$.

This comparison imposes one common orbit. The main study also fits four orbital coefficients afresh in each training fold. These are different questions. Selecting parameters after inspecting the held errors yields an optimistic minimum on these data. A strictly positive lower bound on the change proves that the specified family cannot improve this score. It gives no confidence level, occurrence probability or exclusion of a smaller or differently modelled companion.

## Continuous search over dark circular companions

Use $C=86400(1000\varpi_{\rm mas})/(2\pi\,{\rm au}_{\rm m})$ with $1\ \mathrm{au}=149597870700$ m. For a dark companion on a circular orbit, $K=\alpha|\sin i|/(CP)$ in m/s for $P$ in days and $\alpha$ in µas. Hence at a chosen ceiling $k$,

$$
0\le h=\tfrac12\alpha(1-|\cos i|)\le
 H(P)=\tfrac12\alpha\left(1-\sqrt{1-\min(1,kCP/\alpha)^2}\right).
$$

Let $x,y$ be the two scan-axis columns, $c_j=\cos(2\pi t_j/P)$ and $s_j=\sin(2\pi t_j/P)$. For sense $\epsilon=\pm1$ take

$$
D_\epsilon=\frac{L}{\sqrt{n}}\,[xc+\epsilon ys,\; yc-\epsilon xs].
$$

Products inside the brackets are elementwise. Denote $D=D_\epsilon$, $F=D_{-\epsilon}$ and $r'=r/\sqrt{n}$. Every projected track has the form $(\alpha-h)Dv+hFw$ after applying $L/\sqrt n$, where $v,w$ are independent unit vectors. This follows by splitting the complex displacement $E+\mathrm{i}N$ into rotations with opposite senses. The dominant rotation has radius $\alpha-h$. In this convention $\cos i=-\epsilon(1-2h/\alpha)$.

For $z=r'-\alpha Dv$, the squared score is

$$
q=\|z\|^2+2h(z^\top Dv-z^\top Fw)+h^2\|Dv-Fw\|^2.
$$

Dropping the final nonnegative term gives a lower bound.

$$
q\ge\|z\|^2+2H\min(0,z^\top Dv-\|F^\top z\|).
$$

For the upper bound take $w$ parallel to $F^\top z$ and minimize the **full** quadratic over $h\in[0,H]$. A zero vector admits any direction. The resulting examples are admissible under the velocity ceiling, which is wider than the pointwise Lick constraint. An example at 5 m/s need not agree with those velocities.

### Allowances between knots

Write $\Delta_D$ for the difference of the two eigenvalues of $D^\top D$. For fixed $h$ and secondary angle the phase interpolation error in $q$ between adjacent directions on an $m$-point circle is bounded by

$$
\left(\frac{\pi}{m}\right)^2\left[
\alpha^2\Delta_D+\alpha\{\|D^\top r'\|+H\|F^\top D\|_2\}\right].
$$

The quadratic form on a unit circle has second derivative bounded by twice that eigenvalue difference. Linear terms contribute at most twice the corresponding vector norm. The remainder for linear interpolation on a step $\delta$ is at most $\delta^2\sup |q''|/8$. Apply it to the full smooth loss at fixed angles before minimizing. The relaxed minimum itself need not be smooth.

For a period increment $\Delta P$, write $\rho_j=\sqrt{x_j^2+y_j^2}$ and $a_j=2\pi|t_j|/P_{\min}^2$. Let $d_\ell=\|L\|_2\,\mathrm{RMS}(\rho k_\ell)$ with $k_0=1$, $k_1=a$ and $k_2=a^2+2a/P_{\min}$. A uniform bound for the period interpolation error is

$$
\frac{\Delta P^2}{8}\;2\left[(\alpha d_1)^2+(\|r'\|+\alpha d_0)\alpha d_2\right].
$$

The same $h$ can be continued to the endpoints of each cell without requiring it to pass the velocity condition there. Both ends allow the largest $H$ of the cell for the lower bound. Actual examples always use their own period's ceiling. The Gaia domain uses a 0.1-day step and 2,048 angular samples per sense. Hipparcos uses 0.025 d for its longer phase lever arm. A fixed-period minimum uses no period allowance. The scripts use double precision and analytic discretization allowances, without directed rounding.

At fixed $k$ the normalized directions remain admissible if the radius shrinks. For any one such direction $a$, the excess squared loss is proportional to $\alpha^2 a^\top a-2\alpha r^\top a$. Once it is positive for every admissible direction it remains positive at every larger radius. [threshold.py](threshold.py) retains a feasible improving lower endpoint and a higher endpoint with positive lower excess, without assigning them any probabilistic meaning.


## Data inside a Gaia transit

[refit_ccd.py](refit_ccd.py) subtracts 32 example orbits from the individual retained CCDs before refitting the first astrometric solution. All 288 examples are also verified by direct visit-level group refits. To cover other orbits, denote CCD and visit astrometric rows by $x_{ij},\bar x_i$ and their first two entries by $b_{ij},\bar b_i$. The difference of the two orbital projections per unit radius has magnitude at most

$$
\|b_{ij}-\bar b_i\|+
\|\bar b_i\|\frac{2\pi}{P_{\min}} |t_{ij}-\bar t_i|.
$$

The shift in fitted CCD astrometry at the common visit row cancels under $L$ because $LX=0$. The remaining within-visit contribution from the training solution is bounded by

$$
\|(x_{ij}-\bar x_i) X_{\rm train}^+\|_2 \ \|\rho_{\rm train}\|_2 ,
$$

where $\rho_{\rm train}$ contains the norms of the training CCD axes. We evaluate the first norm with a thin QR decomposition. For the median and for a positively weighted mean, perturbing all CCD values by at most $b$ changes the visit by at most $b$. Take the maximum of the summed allowances over valid CCDs in each visit and multiply by the entrywise absolute value of $L$ for the omitted rows. The resulting RMS times the radius bounds the difference of prediction RMS values. This calculation keeps the selected CCD set, metadata and weights fixed.

## What the Lick region tests

For each specified period the standard model uses 608 nightly bins of 638 public [Fischer, Marcy & Spronck measurements](https://arxiv.org/pdf/1310.7315#page=10), four zero points, a trend, a cosine and a sine. It adds 5 m/s in quadrature to the formal uncertainties. The early CCD 8 labels form a separate era. Alternatives merge or omit those labels, use longer blocks, remove weighting or add a quadratic trend. See the [source record](../independent_validation/Sources.md).

Reverse leverage-adjusted residual signs by 90-day block in 10,000 draws. At a fixed period the 95th percentile $q$ of the distance of the two-dimensional Fourier displacement supplies the radius around the fitted coefficient vector $b$. The pointwise amplitude bound is $\|b\|+q$. For a specified orbit compare both signs of $K(\cos u,-\sin u)$ to $b$. The closer sign determines the phase diagnostic. All sampled standard disks contain zero velocity, and every disk at the 233 sampled periods lies within the 5 m/s circle. The [grid brackets](rv_grid_bracket.tsv) therefore use the broader 5 m/s family for the lower endpoint and exact face-on examples for the upper endpoint. No interpolation of bootstrap quantiles is required. These are conditional checks, with no adjustment for simultaneous period selection.

## How much residual offset to allow

After the 58-star visit correction, one may estimate a residual signed offset from a target's own training visits. Let $r_0,r_1$ be the held errors at zero and full allowance. In each fold the least-squares coefficients of the other astrometric terms are affine in the offset. The error for fraction $\lambda$ of the free estimate is exactly $r_0+\lambda(r_1-r_0)$. The same interpolation applies to $L$. A value between zero and one shrinks the residual offset toward zero.

To set that fraction, omit a whole calibrator and refit the entire external correction on the other 57 stars. Repeat that star's time-group forecasts. Denote its error vectors by $a,b$ at zero and full allowance, and let $d=b-a$. Choose a single fraction per CCD method to minimize the training mean of

$$
\frac{\|a+\lambda d\|^2}{\|a\|^2+\|b\|^2}.
$$

This gives $\lambda=\operatorname{clip}_{[0,1]}(-\sum a^\top d/D\, /\,\sum d^\top d/D)$, where $D=\|a\|^2+\|b\|^2$ is star-specific. The symmetric scale bounds each training contribution and limits domination by one strong orbit. The orbit-omitted and screened-only versions of this **loss** keep the other calibrators available for training the external coefficients. Separate calibration alternatives in [calibrations.tsv](calibrations.tsv) actually remove these stars from the coefficient fits.

Every one of the 10,000 whole-star resamples refits the rule, omitting all copies together. Training uncertainty is paired with an independent resample of evaluation stars within each pre-existing colour stratum. Groups by companion evidence are descriptive and can differ in colour and magnitude. A second interval fixes the trained rule and resamples only the evaluation stars. At the boundary $\lambda=0$ many bootstrap ties can occur and a percentile interval need not be symmetric or have nominal coverage. A direct check recomputes the nominal and 32 randomly chosen resamples per reduction by fitting the visits and minimizing the scalar loss.

For target injections at 385.2 days the [offset test](offset_injections.tsv) uses 1,024 isotropic directions and their negatives on the measured background. The freely fitted four-column orbit absorbs an added circular orbit of exactly that period. The known-period score test compares this fit to the corresponding no-orbit fit after the injection. Opposite signs are paired. The simulation is at visit level and imposes no RV constraint. Its additional power loss measures attenuation relative to the standard five-column projection.

## Hipparcos and simultaneous improvement

The parent [Hipparcos analysis](../independent_validation/target_checks.py) infers one rejected record by reproducing the catalogue solution. We use the same 71 scans. [HTOF Table 1](https://arxiv.org/pdf/2109.06761#page=5) gives the J1991.25 convention for Hipparcos-2 relative epochs. We separately use the local BJD column for the orbital phase and keep all 72 scans in another test. Group forecasts omit all rows of one satellite orbit. Both the global fit and the group predictions use inverse-variance weights. The standardized sum of squares equals weighted RMS squared times the sum of inverse variances. The global statistic is a formal chi-square under independent Gaussian measurement errors. The group statistic reuses training observations and has no such distribution here.

Orbit propagation fixes period and orientation at both epochs with the same east and north convention. The two missions refit separate position, proper motion and parallax. We use the small-angle model of the parent check. We neglect changes of projected orbit size and tangent basis over the baseline. This tests scan consistency, without fitting a common reference frame, astrometric acceleration or an orbit for the long-period candidate.

For mission $j$ use fractional excess $q_j/q_{j,0}-1$. A jointly improving track requires all excesses to be negative at the same parameters. On each sense, period and direction cell, take the minimum of the four lower vertex bounds for each mission after the interpolation allowances. The maximum of those individual lower bounds is a lower bound on the maximum fractional excess anywhere inside the cell. Minimize this bound over the cells. A positive result precludes joint improvement. An explicit common example with negative maximum establishes feasibility. The Hipparcos and Gaia errors do not need to be statistically independent for this logical test.

The primary joint mesh uses steps of 0.05 d and $2\pi/1024$ per sense. [audit_cells.py](audit_cells.py) tests 114,688 individual inequalities including both sides of the angular seam. The [deletion check](influence.tsv) repeats the Hipparcos forecasts after omission of each of the 24 accepted satellite orbits. Only five Gaia variants need evaluation because the other eleven cannot improve on Gaia alone. [refine_influence.py](refine_influence.py) tackles two indeterminate signs with an explicit feasible example or narrower cells. Read [influence_refined.tsv](influence_refined.tsv) in place of those two rows. Its example for uncorrected weighted data uses the relaxed 5 m/s ceiling and is too close to equality to bear weight. These extra checks were developed after seeing the full sample.

### Every offset fraction

For fixed physical parameters the Gaia **unnormalized** excess of mean squares is quadratic in $\lambda$. Write $\Delta r=r_1-r_0$ and $A=\alpha\|L_1-L_0\|_2\,\mathrm{RMS}(\rho)$. The change in projected track RMS between endpoints is at most $A$. The absolute curvature of the excess is bounded by $2[A^2+2A\,\mathrm{RMS}(\Delta r)]$. Subtract the corresponding linear interpolation allowance with step 0.05 in $\lambda$. Within cells where a Hipparcos gain remains possible, let $v$ be the positive lower bound on the excess mean square. The reference RMS is bounded above by the larger endpoint RMS $b$, so the increase is at least $\sqrt{b^2+v}-b$. Subtract the larger of the two within-visit allowances. This gives the final column of [offset_range.tsv](offset_range.tsv). It refers to the same fixed calibration with a residual target offset, conditional on both the Hipparcos sample and the orbit family.

## Conditional simulations

The [simulation](sensitivity_joint.py) uses the leverage-adjusted grouped sign experiment specified in [Detection_plan.md](Detection_plan.md). Within each group, premultiply the residual by the inverse square root of the diagonal block of the residual projector, after whitening for Hipparcos. Use one random sign per group. Gaia uses paired signs for both CCD reductions and propagates the stored whole-star calibration draws. Hipparcos uses independent signs, or independent Gaussian errors at the formal scales as a sensitivity check. The simulated observations enter the fixed visit-level group operators. Every comparison uses the same nuisance fits in its no-orbit and orbit scores.

The exact injected track, a common improvement anywhere on the specified grid, and a grid track selected by the Gaia scores alone are three separate events. For the third, select the best Gaia trial unconditionally and require gains on both missions. A further diagnostic requires the chosen period to be within 1% of the injection. The same circular template must improve both Gaia reductions and Hipparcos for the three-score test. The simulations test a narrow, selected region of periods and two exact radii. They do not calibrate a blind discovery procedure. Real residuals can include astrophysical variability as well as instrumental errors. A new season of observations would test the same ephemeris independently.


## An offset that preserves one specified period

The motivation, training loss and scope appear in [the preservation note](Preservation_plan.md). In a training fold let $B=[X,A(385.2)]$ and let $u=(I-BB^+)\mathbf 1$ on the training rows. The offset in the joint fit has coefficient

$$
c=\frac{u^\top y}{u^\top u}.
$$

The equality $u^\top\mathbf 1=u^\top u$ gives unit response to an added constant, and $u^\top B=0$ gives zero response to any added linear combination of the four orbital columns. Only $\lambda c$ is subtracted. The orbit fit and the fit without an orbit then use the same corrected observations. The operation leaves arbitrary added signals in the specified subspace unchanged at visit level, with fixed input selection and nuisance predictors. It does not recover the part lost to the subsequent parallax fit.

[The implementation](offset_training.py) forms a matrix $D$ whose rows evaluate $c$ on the appropriate training visits. The corresponding prediction operator is $L_{\lambda}=L_0-\lambda\,\operatorname{diag}(L_0\mathbf 1)D$. Testing the matrix and independent direct injections on [183 stars](preserve_identity.tsv) gives a maximum absolute offset perturbation below $10^{-7}$ µas. This is a numerical check of an algebraic property. It says nothing about whether an observed periodicity has a stellar or detector origin.

For a trial period $P$, let $Q R$ be a thin QR factorization of $L_0 A(P)$. [The response curves](preserve_curve.tsv) report

$$
\max_{v\ne0}\frac{\|(L_\lambda-L_0)A(P)v\|}{\|L_0 A(P)v\|}
=\|(L_\lambda-L_0)A(P)R^{-1}\|_2.
$$

This measures the largest fractional change in the vector of omitted-group predictions of a pure signal. It differs from the fraction of power lost to fitting an offset on all visits. The two additional columns for minimum and maximum RMS ratio are the extreme singular values of $L_\lambda A(P)R^{-1}$. The reference and the new rule see exactly the same added signal. Their noise responses and the scores of their subsequent orbit fits can differ.

Both the ordinary and the modified rule draw new calibration stars inside every training bootstrap and repeat the out-of-star optimization. The fractions derived from all 58 calibrators are 0 and 0.41193 for the ordinary rule, 0.03767 and 0.08691 for the modified rule, in median and weighted CCD order. The corresponding 2.5th to 97.5th percentiles are 0 to 0.383, 0.064 to 0.688, 0 to 0.112 and 0.015 to 0.188. For the modified rule the paired median gains over the reference on the 99 stars are −0.164 µas (−0.694 to 1.140) and +0.388 µas (−0.998 to 8.435). The retained reference uses no target data to estimate any offset.

## Companion checks and the historical RV sample

The [host check](Host_check.md) uses the β Pic c template after subtraction of the predicted b orbit and all twelve earlier RV ephemerides for nine hosts in the two magnitude tests. The latter use the same experimental capped external model as the parent analysis. We estimated one offset at 385.2 days per training fold and held it fixed for both members of each prediction comparison. The period-preserving identity applies to this one sinusoid, irrespective of which ephemeris is subsequently fitted. See [known_hosts.tsv](known_hosts.tsv) and the [parent source list](../independent_validation/Sources.md).

The eleven stars with historical RV summaries are the overlap of [Hekker et al. (2006), Table 2](https://arxiv.org/pdf/astro-ph/0604502#page=5) with the original bright-star sample. Of those, eight have neither an orbit label nor a caution flag in the earlier screen. Seven of the eight were originally calibration stars. For each such star $i$, train on the 57 others. When choosing a fraction from the out-of-star loss of another star $j$, omit both $i$ and $j$. HIP 112724 was in the original evaluation set and never trained the correction. All eight [CCD files](historical) match the earlier [epoch digests](../independent_validation/training/inputs/metadata.json). [The auxiliary velocities](historical/scales.tsv) reproduce the input perspective scales. A blank velocity uses zero as in the original processing. These are unrelated to the historical RV scatters.

[The deletion check](stable_followup.py) uses every one of those eight stars and four designs. Starting with five parameters, the additions are a signed constant, the third and fifth scan-angle harmonics, or both. For each deletion we preserve the original time groups, remove one whole group and run grouped prediction on the rest. Within every fold, both the deleted and the predicted groups are absent from the initial CCD solution and subsequent astrometric fit. The two reductions share those exclusions. [All 2,384 results](stable_deletions.tsv) are included. For HIP 112724 the smallest reference gains over its 48 deletions are 22.0 and 18.5 µas.

The [same-release follow-up](DR4_check.md) was motivated by that result. We cross-matched the eleven stars to the [Gaia DR4 supplementary two-body table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit_supp.html), stored in the offline archive as `independent_validation/raw/nss_two_body_orbit_supp.csv`. For each match we check the sky coefficients obtained from the physical elements against all four tabulated Thiele–Innes constants. Under the [Gaia epoch convention](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html), periastron time is relative to J2017.5 for these records. We use the fitted eccentricity, phase and line of nodes. The fixed published track, a signed rescaling learned in each fold, and four free sky coefficients are separate fits. The amplitude fraction in Figure S5 is an all-visit projection, not a predictive measurement. The dark-companion velocity calculation uses the orbital parallax, the inclination and the factor $1/\sqrt{1-e^2}$. None of the three catalogue records uses RVs.

Three observations guide interpretation.

* The control stars had historical velocity scatter of 12.1 to 19.8 m/s. We do not have the individual dates from those summaries. A semi-amplitude and a sampled scatter are different quantities. We make no detection claim or formal rejection from that comparison.
* The Gaia fits and the archived catalogue are based on overlapping data. The fixed-track prediction differences describe changes under calibration, even though the catalogue elements already used the Gaia observing window. They cannot establish independent replication.
* The [sensitivity table](nss_sensitivity.tsv) records the recovered signed scale, uncertainty from refitting the calibrators, and a second interval resampling the held group's error contributions in addition. An evaluated source is excluded in all training draws. The second interval reweights existing held errors by intact group and leaves their training fits fixed. Both intervals condition on the chosen stars, measurements and orbital templates. HIP 83000 in the weighted reduction has a corrected full-track gain of −66.2 µas with a joint interval of −212.0 to +55.5 µas.

[The exclusion fits](nss_filter.py) remove two near-year DR4 cases, all nine matches to the seven queried non-single-star products, or the union of those nine and ten earlier orbit hosts. Four overlap, so the three fits use 56, 49 and 43 stars. In every paired resample we remove all occurrences of the indicated stars from the same 58 draws. This allows the number of retained copies to vary. Refit the external coefficients on each retained set. Evaluate unchanged held groups for the 99 colour checks and resample within batch and colour side. The intervals in [nss_tests.tsv](nss_tests.tsv) include both training and test-star variation. Those in [nss_tau.tsv](nss_tau.tsv) include calibration variation only. All catalogue exclusions are exploratory.


## Why the interval was widened

For the 590 µas radius, the best reference trials in the original search were at the short-period boundary. The [band note](Band_check.md) records the additional check using the 310–410 day range discussed in [Gaia Collaboration, Kervella et al., Section 5.1](https://arxiv.org/pdf/2612.03619v2#page=15). The Gaia authors list τ Ceti among the likely spurious cases affected by detector saturation in [Table A.8](https://arxiv.org/pdf/2612.03619v2#page=35). Neither colour nor a common along-scan offset alone identifies the mechanism. We did not use the outcome to change the primary range or its simulations.

[The wider search](band_check.py) repeats both reference CCD reductions and their free-offset versions with the same projected tracks, 71 Hipparcos scans and 5 m/s ceiling. The continuous Gaia comparison uses 0.1 d knots and 2,048 directions per sense. Overlapping tiles cover all endpoints. The common comparison uses 0.05 d and 1,024 directions. The [Lick fits](band_rv.tsv) re-use the same block signs for every period, including the original 233 grid points. We directly checked that these overlapping results agree. The wider interval has a maximum standard pointwise bound of 5.906 m/s at 362 d. The maximum across all six reductions is 6.897 m/s. A 5 m/s ceiling is a conditional sensitivity choice and does not contain every pointwise region in this wider test. We therefore repeated the two-mission calculation with a uniform 7 m/s ceiling. Neither ceiling is a simultaneous statistical interval.

The [refinement](band_refine.py) uses period steps of 0.01 d and 4,096 directions in the three most sensitive 5 d blocks. At 590 µas with the reference correction and 7 m/s ceiling, the lower bounds on the largest fractional squared-score increase for Gaia and Hipparcos are 0.08286 (median) and 0.000788 (weighted), rounded. To extend the CCD allowance to 310 d we can multiply its previous value by $373.6/310$. Only the sub-visit phase term scales with reciprocal period. At 590 µas that conservative bound is below 0.071 µas for the reference correction. The smaller positive joint bound still corresponds to more than 0.15 µas in weighted Gaia RMS if Hipparcos can improve.

Two examples illustrate the dependence on calibration and phase. The [example table](band_examples.tsv) reports the changes in both Hipparcos scores and all four Gaia scores. Every case includes the direct refit on all retained CCDs. Its [velocity table](band_velocities.tsv) includes all six analyses at the actual trial period.

| Trial with 590 µas | Standard velocity check | Change in Gaia RMS, median / weighted | Change in grouped Hipparcos score |
|---|---|---|---|
| 362.00 d, 5 m/s best weighted candidate | Fourier distance 2.709 m/s versus radius 2.635 m/s | +28.35 / −2.15 µas | +42.18 |
| 362.00 d, 3.272 m/s matching the Lick vector | Inside by construction | +28.63 / −2.03 µas | +42.39 |
| 365.85 d, face-on, reference correction | Zero lies inside the standard disk | +38.19 / +19.34 µas | −0.52 |
| The same 365.85 d orbit with a free offset | Same velocity | +22.90 / −1.86 µas | −0.52 |

For the second row, set the phase to the signed direction of the fitted RV coefficients, use $K$ to solve for each of the two inclinations and test 720 nodes at half-degree steps. This constructs a feasible example. We make no optimality claim under an exact RV-phase restriction. The last two rows use the same orbit. The face-on geometry is convenient for a geometric search, but zero is outside the standard velocity disk at 507 of the 1,001 wide grid points.

### The 350 µas three-score case

This test requires one orbit to improve both Gaia reductions and the Hipparcos group prediction. Under the uniform 5 m/s ceiling, the sign of the continuous lower bound is positive for the reference calibration. Under 7 m/s the initial interval straddles zero. [A constrained search](band_joint.py) gives a verified negative example at 366.36596 d, $K=7$ m/s. Its largest fractional change is −0.000307. The actual velocity vector is outside all six pointwise regions at that period. This is a numerical exception to the looser ceiling, not evidence of a planet.

The lower bound with a 7 m/s ceiling is positive except in one sense of rotation in the 365–370 d block. There we repeated the cell test at each of 51 grid periods with zero period step, 8,192 directions and the actual pointwise amplitude ceiling. [These checks](band_disk_cells.tsv) give positive lower bounds of at least 0.000901 with the standard reduction and 0.000462 with the largest of the six upper limits. Together with the remaining blocks they cover all 1,001 sampled periods. The conclusion under these varying RV bounds is discrete. It does not interpolate RV quantiles or propagate a joint probability.

## Reproduction and checks

The archived tables use decimal Gaia and transit IDs. Read them as strings. Gains in the control comparisons are reference RMS minus model RMS, so a positive gain helps. Changes in the orbit tables and the period figures use orbit score minus baseline score, so a negative change helps. In all tables the units for angular residuals and errors are µas unless specified. Velocity amplitudes are in m/s.

The [reproduction driver](reproduce.py) isolates the numerical stages in separate Python processes. The [regression tests](verify.py) recompute projections, compare viewpoints of the same fit, check table identities and examine example inequalities. The [orbit viewer tests](check_explorer.js) independently fit both velocity coefficients for all 1,001 periods and compare 72 example orbits with Python results. [The comparison tests](check_compare.js) check 72 combinations of model, reduction and test group at two chart sizes. The JavaScript tests use a simulated DOM. They do not establish that every browser draws the full page identically.


A [direct resampling audit](check_training.py) starts with the original star sample and 32 bootstrap draws equally spaced in index from 1 to 10,000. For each represented star it removes every copy, calls the same external calibration fitter, and works directly with the held CCD reductions. It refits the target terms by least squares in each group, stacks normalized visit errors and uses a bounded scalar optimizer for the mixing fraction. This calculation avoids the stored moment matrices and the analytic training minimizer. Over the four combinations of rule and CCD reduction the largest difference in fraction was below $5.4\times10^{-8}$ and the largest difference in normalized loss below $6.5\times10^{-12}$. The original sample has 2,121 held time groups across the 58 training stars for each reduction. This is a numerical cross-check on a subset of the draws. It does not supply independent observations.
