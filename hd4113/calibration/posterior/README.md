# HD 4113 orbital posterior with Hipparcos-2

[Gaia calibration](../README.md) · [Input model](model.py) · [Likelihood](likelihood.cpp) · [Sampler](refine.py) · [Diagnostics](report.py) · [GRAVITY and independent Hipparcos calibration](GRAVITY.md)

This optional analysis fits the orbits of b and C simultaneously to Hipparcos intermediate astrometry, Gaia DR4 along-scan data, radial velocities and two SPHERE epochs. The matched comparison drops Hipparcos while retaining the same orbital priors and Gaia covariance. It measures the information added by the earlier sky positions. All inputs and outputs under `../work/` are local. Keep team velocities, fit results, diagnostics and chains out of version control.

## Reproduce the fits

Use Python, curl, a C++17 compiler and the [Python dependencies](requirements.txt). The reference installation used Python 3.9, NumPy 1.24.4, SciPy 1.8.0, Astropy 6.0.1, Matplotlib 3.5.1 and scikit-learn 1.1.1. On macOS the build uses `xcrun`. From `hd4113/calibration` in a fresh working copy, run

```sh
export HD4113_DATA=/absolute/path/to/team/HD4113
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -m pip install -r posterior/requirements.txt
./run.sh
python3 joint.py --rv-dir "$HD4113_DATA"
cd posterior
python3 -m unittest -v test_posterior
python3 prepare.py
./build.sh
./run.sh shared 12
python3 check.py
./refine.sh shared
python3 report.py shared
python3 full.py
python3 predictive.py
python3 robustness.py
./run.sh nohip 10
./refine.sh nohip
./refine.sh nohip2
python3 report.py nohip2
python3 plot.py
```

The first two analysis commands prepare `work/epoch.xml` and `work/joint.json`. The likelihood optimization supplies starting values only. Skip these steps when both inputs already exist and match the data. The two run scripts in the example are in different directories. The sampling scripts launch four local processes. Pilot chunks resume from saved random states after checking the input manifests. Production runs protect existing chains and frozen proposals. Use a fresh working copy for an independent rerun.

Supply the [five RV files](../README.md#optional-two-companion-fit) and `HD4113_hip2.abs` in `HD4113_DATA`. The latter has a header and eight space-separated columns in the order `JD IORB EPOCH PARF CPSI SPSI RES SRES`. These are the seven numeric fields of the van Leeuwen 2007 DVD record `HIP003391.d` preceded by a date column. The code reconstructs dates from the more precise fractional Julian years relative to J1991.25. RES and SRES are in mas. The local input directory can also be configured in `../work/posterior/data_dir.txt` relative to this script directory. Otherwise it defaults to `../work/inputs`.

[prepare.py](prepare.py) caches the public HIP 3391 catalogue record and [control-star query](frame.py) from [ESA Gaia Archive TAP](https://gea.esac.esa.int/tap-server/tap). A repeat run validates the cache. The query links Hipparcos-2 to DR3 best neighbours and then to identical DR4 source IDs. Large positional, proper motion or parallax discrepancies are filtered. The target is excluded. Archive responses and team inputs are fingerprinted in each pilot manifest. Acknowledge [ESA, Gaia and DPAC](https://www.cosmos.esa.int/web/gaia-users/credits) when using the observations.

## Measurement model

- Reconstruct each Hipparcos along-scan datum by adding the reference five-parameter prediction to the residual. Use CPSI east and SPSI north. A weighted fit to the residuals must recover zero corrections within 0.01 mas or mas/yr. The catalogue is used once as a reference for these data. The fit has no second target catalogue constraint.
- Subtract median Hipparcos minus Gaia offsets at J1991.25 estimated within 22° of the target. Propagate field stars with radial velocities where available. Use zero for missing velocities. Allow five residual offsets with independent zero-mean Gaussian priors. Each width is the largest of a bootstrap standard deviation, the maximum change among spatial, magnitude and colour splits, and a floor of 0.25 mas per position, 0.10 mas/yr per motion or 0.10 mas in parallax. This is an empirical local frame model. The absolute reference may still have systematic errors.
- Use Gaia epoch measurements selected by AGIS. Combine CCDs by inverse variance, retaining projected scan, parallax and colour factors. Compute orbits at the weighted TDB transit times. Use Gaia east and north coefficients sin and cos of the scan position angle. The common reference epoch is J2017.5. Perspective uses a fixed radial velocity of 5.063 km/s and parallax of 23.84 mas for the small fractional distance change only. The parallax for the astrometric and orbital displacements is fitted.
- Use seven RV groups with independent zero points and white noise scales. Assume the supplied BJDs are TDB-compatible. Use one SPHERE reduction per date with independent separation and tangential errors from [Cheetham et al. 2018, Table 3](https://arxiv.org/pdf/1712.05217#page=5). Compute the position of C relative to A by removing the primary's inner reflex from the outer Jacobi separation.
- The two fixed Keplerian orbits share a host mass. The optical photocentre follows A. Wide B, orbital interactions, companion light, stellar activity correlations and cross-epoch imaging calibration errors are omitted.

## Parameters and priors

The nonlinear vector in [model.py](model.py) has 24 entries. All orbital angles have uniform priors over one turn, apart from the inclinations, which are isotropic. Radial velocity is positive away from us. Nodes are measured east of north at the receding crossing. The periastron angle for b is stellar. For C it refers to the relative orbit. Both angular momentum vectors use the same convention.

| Quantity | Prior |
|---|---|
| Period and stellar RV amplitude of b | Log uniform on 510–540 days and 10–300 m/s |
| Phase and eccentricity of b | Periastron uniform within one period centred on JD 2451145, eccentricity uniform from 0 to 0.985 |
| C | Log uniform period 40–6,000 yr and mass 5–300 Jupiter masses, uniform eccentricity from 0 to 0.98, uniform mean anomaly |
| Host mass | Gaussian with mean 1.05 and SD 0.07 solar masses, truncated to 0.5–1.6 |
| Seven RV jitters | Independent half-normal, each with scale 10 m/s |
| Hipparcos extra error | Independent across abscissae, half-normal scale 2.16 mas, informed by [Feng et al. 2024](https://iopscience.iop.org/article/10.3847/1538-4365/ad27d2) |
| Gaia extra error | Half-normal scale 50 μas, a common additive offset per group of transits separated from the next group by a gap over one day |

For b the full spectroscopic mass function determines the companion mass. For C the sampling coordinates are projected radius ρ, position angle, receding depth and three velocity components at JD 2457589.5. For gravitational parameter μ, semimajor axis a and eccentricity e, the coordinate density is proportional to `ρ / [m_C (μa)^(3/2) e]`. This accounts for the Delaunay volume element and the cylindrical sky coordinates. [Synthetic tests](test_posterior.py) differentiate the transformation numerically and check the state recovered from the elements in both directions of sky motion.

[likelihood.cpp](likelihood.cpp) integrates 18 linear parameters analytically. These comprise seven RV zero points, two position offsets, two proper motions, parallax, colour and the five residual frame terms. The first 13 have flat priors. Both covariance and Gaussian integration determinants enter the score. The score is defined up to constants within a model. It cannot be used for a Bayes factor across data sets. The compiled module holds one active model per process.

## Sampling and output

Four differential evolution pilot ensembles with 48 walkers explore both orientations. The first production proposal is fitted to a subsample from pilot steps 2,001–6,000. The `nohip` run is a second training stage for `nohip2`. Its velocity-dependent change of coordinates has a unit Jacobian. Use `nohip2` for the comparison. The frozen multivariate Student mixtures propose global jumps with the exact Metropolis–Hastings correction. Symmetric local moves update all parameters or only noise terms. Each of four seeded batches evolves six separate chains with a shared move type per iteration and no exchange of states. Each chain has 16,000 iterations. Discard the first 2,000 per chain and exclude all training samples.

The outputs below are relative to `../work/posterior/`.

| Output | Contents |
|---|---|
| `shared/full_posterior.npz` | All retained draws as arrays of shape (24, 14000), including Gaussian conditional draws of the linear terms. Index with `numpy.load` using `m_b`, `m_C`, `P_C`, `i_b`, `i_C`, `mutual` and other field names. |
| `shared/full_linear.json` | Quantiles and convergence diagnostics for all 18 linear terms using the unthinned archive |
| `shared/production0.npz` through `production3.npz` | Raw states including burn-in. Array `p` has axes step, chain, coordinate. The coordinate order is in `shared/input0.json`. |
| `shared/posterior.json` and `nohip2/posterior.json` | Full-chain orbital statistics, rank-normalized and folded split R̂, bulk and tail ESS, branch probabilities, compact linear draws summarized separately and prior or noise sensitivity by reweighting |
| `joint_draws.npz` under each case | Every twentieth retained draw with linear terms, chain ID and zero-based step. The comparison omits unused frame terms and Hipparcos jitter. |
| `shared/predictive.json` and `shared/residuals.tsv` | Mean conditional χ² upper-tail probabilities and residual quantiles from 4,200 draws. Type codes 0 to 3 denote RV in m/s, Gaia and Hipparcos in mas, then SPHERE in mas with radial and tangential rows per date. |
| `shared/robustness.json` | Joint-draw importance checks for correlated Hipparcos errors and a prior uniform in the inclination of b |
| `posterior.png` | Comparison of posterior intervals and smoothed densities |

Quantiles are ordered 2.5%, 16%, 50%, 84%, 97.5%. Periods are days for b and Julian years for C. Periastron times are JD. Orbital elements use degrees except the auxiliary projected `PA` in radians. The signed node of b is centred near zero. Use `node_b_360` for display on a full circle. Masses are in Jupiter masses except `star` in solar masses. Distances are au and state velocities are au/yr. RV amplitudes, offsets and jitters are in m/s. Hipparcos jitter is in mas and Gaia jitter in μas. Position offsets relative to the Gaia tangent point and parallax are in mas. Motions are in mas/yr.

[check.py](check.py) integrates the outer state independently with DOP853 and checks the compiled likelihood against a dense covariance calculation with individual CCD times. The posterior predictive checks test total scatter within each group. They cannot establish independence or rule out an unvisited orbital solution.
