# HD 20794 | pilot joint fit
Run from this folder with numpy 2, scipy, astropy, matplotlib, emcee 3.
```
export OPENBLAS_NUM_THREADS=1
for k in 0 0.22 0.45; do python chain.py $k > chain$k.log 2>&1; done
python astro.py >joint.log
python outer.py >outer.log
python plot.py
```
Sources are included. ESA DR4 DataLink EPOCH_ASTROMETRY (gaia.sh), source 4847957293278177024, main.csv via gaiadr4.gaia_source. Hipparcos van Leeuwen 2007 I/311/hip2 HIP 15510 and Nari et al. 2025 J/A+A/693/A297 via VizieR Harvard mirror (see tables.sh for URLs). No duplicate HARPS DRS velocities. prep.py hard-codes catalogue reference values in mas and years from main.csv and hip.tsv. The initial unweighted regression in prep.py is diagnostic only.

RV*.npy contains posterior columns K (m/s), P (days), e, stellar omega and mean anomaly at BJD 2457500 (rad). Local search uniform P 620–680, uniform K 0–2, e density proportional to (1-e)^2 on 0–0.85. Constant 0.79 solar masses. Free linear circular inner signals at 18.3142 and 89.68 days and independent offsets marginalized. YARARA velocities treated as secular-corrected based on their observed slopes. ESPRESSO SBART after fiber upgrade, nightly averaging and -1.43 m/s/yr correction. See rv.py for cuts. Adopted fixed white jitter 1.03/0.96/0.60 m/s, common exponential covariance with 25 d timescale. File suffix gives correlated amplitude in m/s. 0.45 also splits ESPRESSO at BJD 2459700. No full activity model or hyperparameter marginalization.

astro.py reweights RV samples by astrometric likelihood integrated over uniform cos i and node. joint.log shows 5/16/50/84/95 percentiles, joint then RV with isotropic prior alone, masses in Earth units and folded angle in degrees. incl CSV uses dedicated angular quadrature. Gaia transit averages include perspective via tangent plane propagation, fitted position, PM, parallax and colour, 0.19 mas transit floor, iterative downweighting beyond 3 sigma. Hip2 position and PM use approximate uniform 3.1 yr sampling with effective errors 0.6 mas and 0.51 mas/yr, diagonal covariance. Test with larger errors also included. No Hip IAD, no global frame calibration, no gate-specific model. These are pilot estimates.

outer.py uses a separate circular search after projecting the local RV derivatives of the known orbit. Its tiny astrometric signal is neglected in this scan. Uniform true mass 0–3 Jupiter masses, log-uniform period 3–50 yr, uniform phase and isotropic orientation. 8192 Sobol draws per period. Fixed-period mass percentiles assume an additional planet. They are not completeness limits. Global BF is integrated with log period. High eccentricity, alternate mass priors and RV processing transfer functions not assessed.
