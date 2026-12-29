# What powered SN 2015da?

**Companion analysis to the Type IIn Letter · 29 December 2026**

[Read the three-page note](output/pdf/SN2015da_power_sources.pdf) · [Model equations and priors](METHODS.md) · [Reproduce the study](REPRODUCE.md) · [Read the Letter](../iin_review_v2/output/pdf/SN2015da_SN2017hcc_ApJL_review_v2.pdf)

**Continuous interaction between the ejecta and surrounding gas can explain the optical decline of SN 2015da.** In the best-scoring reference model, the fraction of dissipated kinetic energy converted to light falls by about half. A different continuous density profile produces exactly the same heating at fixed efficiency. The light curves cannot distinguish those two mechanisms within this calculation.

The analysis covers 230 measurements over 27–3412 rest-frame days. It includes Gaia G and the RP Hα blend, ground-based g, r and i, and NEOWISE W1 and W2. The 177 fits include alternative power sources, model checks and a prediction test. They use a semi-analytic diffusion and reprocessing prescription. The [discussion Letter](../iin_review_v2/) reports the paired measurements and dust limits separately.

## How the interpretation changed

1. **Five initial models.** The two-zone model leads a steady wind by 19.7 natural log-evidence units in the reference analysis. With the model errors multiplied by 1.7 that difference falls to 0.4. Radioactive decay and a leaking magnetar alone score poorly. Even the fully trapped magnetar has a reference median of −146.2.
2. **Remove the empty interval.** Touching zones score at least as well as the free-gap model in the reference case. The data give no compelling reason to infer a cavity.
3. **Allow the wind to radiate less efficiently.** The continuous model with evolving efficiency leads the reference comparison. Its transition-time medians span days 520–528 across seeds. Excluding both infrared bands gives days 511–514. This timing is driven by the optical data. Coincidence with the day-518 infrared visit cannot establish a causal link.
4. **Test prediction.** When the optical interval is removed, the transition-time medians spread from day 289 to day 572 and individual posteriors are broad. The models miss part of the brightness even when the fractional decline looks right.

### Log evidence by scenario

Each entry is the median over three seeds. Higher values favor that model **within a column**. The model error scales are conditional on the observed data. The evidence is sensitive to the priors, nuisance spectrum, temperature limits and exploration of different solutions. See [seed ranges and trapping controls](output/comparison.csv), [individual runs](output/runs.csv) and [time and efficiency estimates](output/sensitivity.csv).

| Family | Reference | Larger runs | Optical | 34.8 | 53.2 | Wide errors | Cool cap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Wind, evolving efficiency | **−104.1** | **−102.0** | **−106.0** | **−111.0** | **−109.4** | **−168.3** | **−133.0** |
| Touching zones | −119.1 | −115.6 | −125.6 | −120.9 | −118.9 | −172.0 | −163.7 |
| Two zones, free gap | −123.2 | −122.1 | −129.0 | −121.7 | −128.4 | −178.9 | −170.5 |
| Steady wind | −142.9 | −141.2 | −149.1 | −142.2 | −141.6 | −179.3 | −182.3 |
| Wind + radioactivity | −143.8 | −136.1 | −132.4 | −141.4 | −140.0 | −179.8 | −155.1 |
| Magnetar | −179.8 | −173.4 | −169.9 | −183.8 | −177.3 | −205.7 | −195.7 |
| Radioactivity | −430.1 | −428.3 | −422.5 | −421.9 | −459.6 | −361.6 | −478.0 |

The larger runs double the particles and the sweeps per temperature. The 177 fits used 712,433,664 likelihood evaluations in the sampling loops. The optical column omits W1 and W2. The two distance columns fix the distance in Mpc. Wide errors multiply three model terms by 1.7. The final column caps the color temperatures on days 430 and 1200 at 12,000 K. The hot continuum is only an effective description of a spectrum with strong lines.

![Gaia G and RP measurements and W1 and W2 fluxes compared with three interaction models](output/figures/light_curves.png)

Points show the data and input errors. Some RP error bars extend beyond the plot. Lines join the pointwise median of the three within-run median fluxes at measured epochs. The first infrared visits expose a limitation of the assumed two-delay dust response. The observed W1 ratio between days 518 and 351 is **2.17**. For the evolving-efficiency model, the three reference ratios of fitted median fluxes range from **1.26 to 1.49**. [Check both bands](output/infrared_rise.csv).

<details>
<summary>Ground-based optical bands</summary>

![Ground-based g, r and i fluxes and fitted signals](output/figures/ground.png)

</details>

## Can a model predict the missing optical data?

The 21 block fits each omit 52 optical measurements during days 300–650 and retain all infrared visits. The evolving-efficiency wind predicts a G flux ratio near the observed value of 0.404 but usually predicts too little light in the omitted interval. Its median absolute error is 0.521 mag across the withheld points, compared with 0.469 mag for touching zones. [Model scores](output/holdout_by_model.csv) · [Seed-level predictions](output/forecast.csv) · [All omitted points](output/heldout.csv)

![Gaia G and RP predictions during the withheld interval](output/figures/withheld.png)

The shaded interval marks the omitted measurements. The orange line shows the median prediction of the three evolving-efficiency runs. The envelope spans their lowest 16th through highest 84th percentiles in latent flux. The teal line uses all the measurements.

## Why a light curve cannot count shells here

Starting with a fitted wind, one can integrate the shock heating, recover a different velocity by momentum conservation, and choose a continuous mass per radius that gives the identical input power. The [construction](METHODS.md#an-explicit-alternative-density-profile) leaves the initial ejecta, diffusion time and spectral response fixed. We verify it by separately integrating the new mass profile in radius for [24 sampled solutions](output/equivalence_check.csv).

![Two mass-loading and efficiency histories with coincident heating curves and different velocities](output/figures/equivalence.png)

The figure uses one sampled parameter vector. Across all 24 examples, the reconstructed heating agrees to better than four parts in a billion within the numerical model. A spectrum-based velocity constraint could distinguish these solutions if the emitting gas can be linked to the shell. The inferred bulk velocities cannot be equated directly to a measured line width or to an inner dust speed.

## For collaborators

- **Start with the existing results.** Run `python3 -B verify.py` here. The [reproduction guide](REPRODUCE.md) describes every table, a small local example, and the Slurm workflow. The [measurements](measurements.csv), [calibration inputs](inputs.dat) and [source hashes](provenance.csv) are included.
- **Check the spectrum next.** Replace the hot blackbody and independently adjustable Hα fraction with spectroscopically constrained emission. Test the implied velocities against independent line-profile modeling. The fitted efficiency can absorb changes in color, opacity or unmodeled lines.
- **Revisit the infrared rise.** Use the actual heating histories as inputs to the [Letter’s dust models](../iin_review_v2/). Retain the scan covariance and compare deposits of energy, temperatures and emitting areas before assigning the W1 rise to new dust.
- **Keep the claims separate.** The paired Gaia line measurement is empirical. The efficiency transition, the two constructed mass profiles and the preference among heating models all depend on the model assumptions.

**中文摘要**　我们用 230 个测量值完成了 177 次拟合。SN 2015da 的光变支持持续的星周物质相互作用。连续星风中的激波辐射效率在约第 520 天下降，可以解释光学衰减。固定辐射效率并改变星周物质的密度分布，也能产生相同的加热历史。删去第 300–650 天的光学数据后，转变时间变得很不确定。首选模型还低估了 W1 的增亮幅度，因此现有证据不足以确定壳层数目或尘埃起源。
