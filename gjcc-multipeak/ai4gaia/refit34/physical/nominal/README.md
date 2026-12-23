# What remains after subtracting the published short orbit?

Run `python check_nss.py /path/to/refit34` in this directory with NumPy and SciPy. The argument points to the parent AI4Gaia [refit34 directory](https://github.com/phillippro/Gaia-DR4/tree/main/gjcc-multipeak/ai4gaia/refit34). The script uses its accepted transits, common-mode template column and Gaia velocities. The output is [nss_test.csv](nss_test.csv). Set `--out` to preserve the checked-in results.

The [nominal orbit](nss_nominal.csv) is the selected subset of the [ESA Gaia archive](https://gea.esac.esa.int/archive/) response to the following query. Original source IDs require exact integers.

```sql
SELECT * FROM gaiadr4.nss_two_body_orbit
WHERE source_id = 3675257498632709248 AND solution_type = 'Orbital'
```

Use [ESA DR4 orbital conventions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html) with Tperi in days relative to J2017.5 (TCB), position angle east of north and the G-band photocentre semimajor axis in mas. The catalogue fit used these Gaia measurements. Its nominal elements define a diagnostic template only. No independent likelihood or catalogue prior enters this test. The orbital uncertainties are deliberately held fixed.

## Sky and velocity checks

For each source fit five ordinary astrometric terms, sin(3ψ), cos(3ψ) and the stored field template. Compare with two additional acceleration components, then two more jerk components. The full and residual models use these identical nuisance designs. Use the pre-scaled epoch errors and correlation ρ = 0.25 between visits linked by successive gaps of at most 0.3 days, and check ρ = 0 separately. The Gaia-only velocity fit has a free offset and an optional slope. Add 0.30 km/s in quadrature. This conditional comparison fixes the error scale and omits fitted jitter. The χ² values and quoted standard errors are diagnostic and do not replace the full orbital posterior.

A sign of 0 fits the original data. Signs +1 and −1 both subtract the same nominal photocentre orbit from astrometry and the corresponding signed primary velocity from spectroscopy. They cover the two possible ascending nodes. Assuming a dark inner secondary and 1.10 solar masses for the primary, the nominal angular orbit and bias-corrected parallax imply a primary semimajor axis near 0.0924 au and a velocity semiamplitude of 0.568 km/s. The nominal conditional mass of 0.0368 solar masses follows from this dark assumption. Light from the secondary can change that mass. A value in this calculation does not establish that the inner body exists.

For 3675257498632709248 at ρ = 0.25, the fixed short solution gives sky χ² = 57.13. Adding acceleration alone reduces it to 56.78. The better of the two spectroscopic signs gives χ² = 13.11 with a slope, compared to 13.95 for a plain slope and 71.24 for the fixed short orbit with only an offset. On its own this improvement over a plain slope does not require an inner companion. For 1956818887114347904 no nominal inner NSS orbit was present. Its original sky χ² changes from 1010.20 to 297.20 on including acceleration and to 274.29 with jerk. The last value is high and warrants scrutiny of excess scatter.

## Geometry is conditional

Consider an approximately constant acceleration from a distant dark body. In angular units its line-of-sight component has magnitude |RV slope| × corrected parallax / 4.74047. The sky component is the norm of the fitted two-dimensional acceleration, after the nominal template subtraction where applicable. The reported direction is arctan2(sky, line of sight), measured from the nearer line-of-sight pole. This direction is the direction of the acceleration vector, distinct from orbital inclination.

For the preferred sign in the first system the residual slope +0.749 km/s/yr corresponds to 0.298 mas/yr². The residual sky magnitude is 0.0064 mas/yr². We calculate a conservative envelope of the conditional sky ellipse by adding its largest 95% semiaxis to the norm. This yields 0.0326 mas/yr² and a direction within approximately 6.2° of the line of sight **when fixing the slope and the nominal inner orbit**. This illustrative scale omits velocity uncertainty, uncertainty and covariance in the fitted inner orbit, nonconstant acceleration, luminous companions and alternative noise models. It is not a credible limit from the joint fit. The Gaia astrometric and RV time windows also differ. Relaxing the short orbit permits a broader range of geometries.

Credit ESA/Gaia/DPAC and the authors of gaiamock. The 1.10 solar mass assumption uses [the seismic identification](../rv_audit/seismic.csv). The assumed geometric parallax for this diagnostic is parallax minus tentative_parallax_bias from the saved target metadata.
