# Normalized angular momentum deficit (AMD)

[Updated report](../Solar_angular_momentum.pdf) · [Rank estimates](ranks.csv) · [CDF](cdf.csv) · [Independent-pole orbit fits](refits.csv) · [Recovery model](response.npz)

## What is being compared

We use the planetary approximation w = m sqrt(a) with all planets orbiting a common star. The normalized deficit D equals one minus the length of the net orbital angular momentum vector in units of the circular coplanar sum. The vector norm implicitly chooses the invariable plane of the selected planets. For pairs, h = w sqrt(1-e²) and k is its companion's corresponding weight. Compute the norm as hypot(h + k cos I, k sin I). The eccentricity-only floor F uses I = 0. A single has D = F = 1 - sqrt(1-e²). There is no D for a non-host. Stellar spin is excluded.

The reference D is for Jupiter and Saturn, the two planets in [0.25,13) Jupiter masses and [1,12) au. We also provide eight-planet and four-giant values for context. Each uses its own invariable plane. See [JPL Table 1](https://ssd.jpl.nasa.gov/planets/approx_pos.html), [system GM](https://ssd.jpl.nasa.gov/astro_par.html) and [Turrini et al.](https://arxiv.org/abs/2003.05366). The elements describe the approximate J2000 configuration. They are not secular averages.

## Run

Start in this directory in a complete checkout, with the shared [epoch data and requirements](../../earth-jupiter/) and [joint study](../joint/). Base data revision 54c84258319fc52a6db95b022fd3b1b1fb5aa8c7. Python 3.12, Linux, fork multiprocessing, g++ and DejaVu Sans. Rebuilding overwrites local outputs. No network access is needed after installing packages. NASA/JPL solar inputs are in deficit.py. Credit ESA/Gaia/DPAC, Hipparcos 2 and Rosenthal et al. (2021) for CLS. Source names should be read as strings.

    python deficit.py
    python sample.py
    python calibrate.py
    python estimate.py
    python validate.py
    python leverage.py
    (cd ../../earth-jupiter && g++ -O3 -fPIC -shared -o kepler.so likelihood.cpp)
    python orbits.py
    cd ..
    python report.py

The released response.npz permits direct replay with estimate.py and validate.py. No need to regenerate intermediate trials.parquet for this. Report text is specific to this run. Verify all text manually before reuse.

## Generative model

The screen, residual resampling, 15 au period search and pole proxy reuse joint/simulate.py. The AMD proposal replaces the orbital generator. The 489 retained CLS schedules omit HD 33636. Per star we generate 128 trials in each of 18 cells. Cell 0 is noise and cell 17 is a Jupiter–Saturn control at the target mass. The remaining cells contain a single and three pair blocks, each split by F at D_JS, 0.005 and 0.03 with ties in the lower bin. Proposals within F classes use log-uniform masses and axes, independent Beta(0.867,3.03) eccentricities truncated at 0.9, ordered noncrossing pairs and separation beyond sqrt(12) mutual Hill radii. The geometric filter is not a stability integration. Pole separation is uniform in degrees in [0,1.25] or [1.25,20] or uniform in cosine above 20 degrees. Tilt blocks reuse the same mass, axis and eccentricity draws. Mean anomalies are independent.

Observed labels are 0 for no match, 1–4 for singles, 5–8 for two period matches with pole proxy at most 30 degrees, 9–12 for larger proxy. The four sub-bins use the recovered subset's F. Each per-star matrix maps true class to these outcomes, allowing a true pair to appear as a single. Target-star rows get two pooled pseudocounts with the same true state. The control template does not enter the fit. Null triggers without qualifying CLS associations are excluded. Injections assume known masses and eccentricities on a period match. Proxy angles use true injected ephemerides or published ephemerides for the real data. The experiment conditions on schedules, catalogue membership and vetting. It does not correct how stars were recruited or targeted for follow-up.

We reuse the categorical Gibbs sampler in ../joint/population.py with new labels. Independent uniform priors govern hosting and pair fractions. Separate four-component symmetric Dirichlet(0.5) priors describe single and pair F bins. Each pair bin has an independent Dirichlet(1,1,1) over the tilt blocks. Six chains, 1,800 steps, discard 450. At each draw the latent weights mix the within-cell cumulative distributions of D from all injections including failures. No equal prior weights are imposed on the final D histogram. The selected fraction is Pr(D ≤ D_JS) among true pairs, singles, or their mixture. Rank intervals condition on the assumed within-cell shapes. A low percentile means dynamically cold.

## Robustness

The flat and tilted concentration vectors are (2.1,0.75,0.15) and (0.15,2.1,0.75). Sparse and uniform use F concentrations 0.2 or 1. Light and heavy tilt the orbital mass proposals by a factor m to the power −0.5 or +0.5 per planet. Tight uses a 10% period tolerance. Even and odd use split injections. m16 and m84 shift fitted masses, e16 and e84 shift eccentricities for the floating fits where available. Fixed uses catalogue eccentricities. The no-pole check merges both double-detection blocks. The 200 synthetic surveys split calibration and test trials by parity and use shorter chains. They test the assumed model only.

For a separate diagnostic, orbits.py fits two Keplerians using the shared local differential-evolution sampler and likelihood, retaining inclination, node, mass and eccentricity correlations. It uses independent isotropic pole priors, the published period modes, fixed host masses, and conditions both planets on window membership. Two 32-walker ensembles start near the same solution. The scale 2 test doubles the astrometric errors before robust weighting. Chain medians before window filtering and retained fractions help flag weak solutions. These fits do not feed the selection model, avoiding double use of the data. Direct-fit medians are especially sensitive to the pole prior at low astrometric signal.
