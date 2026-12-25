# HD 4113  ·  Investigation record

[Student guide](../Student_guide.pdf) · [Notebook](Investigate.ipynb) · [Draft Letter](../HD4113_Letter.pdf) · [Setup](../README.md)

Make a copy of this file. Add your date, code version, input hashes, hypothesis, choices made before inspecting the outcome, and a short log of changes. The draft states a testable result. Either direction of the sky motion is a legitimate scientific outcome.

## 1. Test the Kozai–Lidov interpretation

![Libration, early stops and low eccentricities by present mutual tilt](tilt.png)

**Question.** Which measured aspects of the two orbits favor repeated libration, and how much information do they contain about b's past eccentricity?

1. Read [the dynamics notes](../DYNAMICS.md) and the first [notebook](Investigate.ipynb) exercise. Sketch the stellar reflex and the relative planetary orbit. Derive the node of b on the moving plane of C. Check why shifting the stellar periapse by 180° changes the sign of the libration center.
2. Reconstruct Table 2 and the lower half of Figure 3. Compare H with L and with the artificial rotations of b's node. Report the denominator for each rate. Explain why the usual 39.2° test for a nearly circular test particle cannot classify this system.
3. Before changing the model, select the eccentricity threshold, pericenter cutoff, time window and a criterion for a meaningful change. Use the same draws for each comparison. Include the trajectories that stop early and state what remains unknown about them.
4. Compare H and L with the direct calculations. Next, choose a random stratified set of librating, circulating, stopped and borderline cases **before** viewing their direct outcomes. Measure agreement and the time at which the models diverge. Reweight a stratified sample to the class proportions before reporting an overall rate.
5. Propagate the Gaia noise experiments below into the dynamics. As a separate extension, test tides and the wide companion B. For a formation study specify initial orbital distributions, the system age and how a simulated system would be selected for observation. Compare forward predictions with the data.

**Deliverable.** Bring an annotated eccentricity–periapse plot, a sensitivity table and two sentences for the abstract. State separately what C can do now and what would establish the origin of the planet’s eccentricity.

## 2. Check the imaging evidence

- Use the [matched-filter offsets](../data/h2.json) and the [classical ADI offsets](../data/classical.json) to reproduce 37.911° and 38.163° for 2016. Document which steps still depend on the original reduction. Explain how a positive east offset maps onto a page with east left. Write the rotation matrix you actually apply.
- Look up the W prediction at JD 2457589.872998847 in the [prediction table](../results/predictions.tsv). After sampling, reproduce it with `analysis/projection.py`. Quote the 16th, 50th and 84th percentiles of PA and separation. Repeat with the inner reflex omitted in your copy of the projection. State which convention is physically correct and how large the difference is.
- Show why a 3.39° rotation at 535 mas is about 32 mas of tangential displacement. Explain why an independent-error calculation for the difference between two reductions of identical exposures is inappropriate.
- Compare H and L, then H and S. In S the 2016 position is artificial. In W both GRAVITY data points remain. Write down which comparison tests the angle alone and which tests the predictive power of other data.
- Bring a one-page memo with one conclusion you trust, the most serious remaining confounder, and a test that could reverse your conclusion.

## 3. Independent camera check

**Question.** Does the simultaneous IFS YJ observation also place C near 38° when reduced without the IRDIS orientation?

1. Before inspecting the source, record your choice of science integrations, wavelength bins, background, center estimator, self-subtraction correction, tracking and time conventions. Define an injection grid and a criterion for an unusable sequence. Freeze them in a dated file. A second student could hold back the final plate orientation until these choices are recorded.
2. The [2016 ESO IFU inventory](ifs_2016.tsv) is an archive metadata extract for 097.C-0893(A). It lists 16 OBJECT files, two OBJECT,CENTER, two OBJECT,FLUX and two SKY, totaling about 1.44 GB according to the archive size estimates. The repository includes the IFU inventory only. Retrieve detector frames and calibration data separately. Preserve the retrieved headers and checksums. Inspect the instrument mode and obtain the associated calibrations, including wavelength, flat-field, trace and distortion products, from [ESO](https://archive.eso.org/). Some metadata fields may be empty. Verify them from the original headers.
3. Derive the rotation with calibration data independent of the target. Check axis direction and parity on a field with several non-collinear stars. Use synthetic east, north, west and south offsets to test signs. Compare the geometric parallactic angle and the recorded header endpoints. Document where the instrument offset and true north enter. Derive the IFS constants separately. Use the [IRDIS plate fit](../../calibration/sphere/blind_plate.py) and [classical reduction](../../calibration/sphere/classical.py) to identify assumptions to test.
4. Recover east and north in independent wavelength and temporal groups. Reprocess injected sources at the measured radius and a range of PAs. Quantify centroid bias, recovery scatter, centroid correlations and coherence across wavelength. Do not count channels or time splits as independent observations when they share calibration.
5. Compare the signed tangent residuals with both H2 reductions and [Cheetham et al. Table 3](https://arxiv.org/pdf/1712.05217#page=5). The published IFS YJ value is 528 ± 5 mas at 41.1° ± 0.4°. A shift near twice the 1.79° true-north term is a clue to investigate. It cannot establish which operation was used in a previous pipeline.
6. If IFS aligns with the remeasurement, test whether both reanalyses inherited a common sign convention. If IFS instead favors the older angles, check channel-dependent offsets and unresolved common systematics before adopting either orbit. If inject-and-recover fails or both angles remain compatible, report the uncertainty and prioritize an independent new epoch.

**Deliverable.** Provide a calibration diagram, two-dimensional covariance by epoch, a table of injection recovery by group, a residual plot and a proposed replacement for the paragraph about the origin of the discrepancy. Preserve a negative result.

## 4. Independent orbit project — the inner pole

**Question.** Does the posterior mass above 90° persist when the Gaia error model changes? Set the model list and summaries in advance. For each fit report the median and 68% and 95% intervals for both inclinations, the node difference, the mutual inclination and both masses. Track P(i_C < 90°) separately from P(I_bC > 90°).

First repeat H under a new run name. The sampler uses that name to seed production. Compare the result with H before drawing conclusions about the noise model. Fix the common within-transit scale at 30 and then 60 microarcseconds as stress tests. These are illustrative values. After preparing the public inputs, run the following from `hd4113/calibration`.

```sh
export HD4113_DATA="$PWD/work/hip2/public"
python3 coralie/sampling.py H_repeat --source public_esa --case joint_h2 --keep 16000 --full --workers 4
python3 coralie/published.py --sample --imaging H --transit-uas 30 --workers 4
python3 coralie/published.py --sample --imaging H --transit-uas 60 --workers 4
```

Inspect `summary.json` and `full_posterior.npz` under `work/inference/samples/{H_repeat,public_esa_fixed30,public_esa_fixed60}`. The sampler trains a proposal for each run. Under a fixed scale the unused jitter coordinate integrates out as a nuisance prior. Check convergence and acceptance for every run. A large shift can make the proposals inefficient. Inspect trace plots, modal coverage and agreement between chain groups. Aim for rank-normalized split R-hat below 1.01 and bulk and tail ESS above 1000 for every reported parameter, with adequate effective counts for event probabilities. Refit with newly trained proposals if chains disagree. Do not infer a Bayes factor by subtracting log posterior densities.

For a new project, use `calibration/work/epoch.xml` and the row mapping in [epoch.py](../../calibration/inference/epoch.py) to construct gate-4-only and leave-one-visibility-period-out tests. Treat a gap greater than four days as a visibility period boundary. Start with the 679 selected CCDs, 77 transits, 40 periods, and 654 gate-4 samples. Check scan geometry and time coverage after each cut. The identities of the 552 good observations in the published acceleration solution remain uncertain. Remove the corresponding rows explicitly, recompute the matrix hash and label each new selection. Keep the H input files unchanged.

**Deliverable.** Make a plot of the inner and outer inclinations under each defensible noise model. If the mutual tilt weakens while the sky direction survives, separate those findings in the abstract. A credible interval that crosses 90° does not establish a retrograde configuration.

## 5. New astrometry

After fitting H, L and W, work from `hd4113/student`. Before inspecting a new point, record its JD TDB, E and N in mas, measurement covariance, absolute north calibration, and any correlation with earlier GRAVITY epochs. Save H and L predictions for that date. The forecast tool assumes a measurement independent of existing data, including its calibration.

```sh
python3 analysis/forecast.py --jd 2461632.8271896173
```

To evaluate an actual measurement append `--measurement E N sigma_E sigma_N correlation`, replacing each name with a number. North is positive upward and PA increases east of north. Inspect the absolute predictive discrepancy for each fit. If both predictions fit poorly, examine shared calibration and model assumptions. A small number of influential draws makes tail likelihood ratios unreliable. Refit using the raw measurement and a joint covariance when calibration errors are shared. Never count alternative reductions of the same frame as independent data.

### Compare the proposed HARPS observations

Read the [one-page forecast](../harps/HD4113_HARPS_forecast.pdf) and [assumptions](../harps/README.md). Compare `two_flanks`, `preferred4` and `contiguous4` in the [designs](../harps/designs.csv) under all three noise models. Record the expected error on the periastron time and mutual inclination separately. Explain why one new RV with an unconstrained offset carries no orbital information.

Use [simulated observations](../harps/simulations.json) to compare the H libration fraction before and after the four visits. Compare H versus L discrimination with the [2 mas astrometric example](../harps/sky_comparison.json). State the decision rule and assumed weights for each forecast. Explain which observation you would request for timing, which for the outer orbit, and what evidence is still needed to test the origin of the eccentricity.

## 6. Sign-off record

| Item to record | Student notes |
| --- | --- |
| Investigator, date, environment, seeds and input hashes | |
| Model list and criteria selected before inspecting results | |
| Largest effect of a defensible calibration change | |
| Independent evidence for sky motion and its limits | |
| What the data say about mutual inclination | |
| Fraction librating, fraction reaching low eccentricity and overlap | |
| Effect of stopping distance, time window and node rotation | |
| Proposed change to abstract and one figure | |
| Remaining data rights, contributions, funding and AI checks | |
