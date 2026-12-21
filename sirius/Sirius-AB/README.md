# Sirius AB astrometry

A student research project on the visual orbit of Sirius AB and the sensitivity of astrometry to unseen companions around Sirius B. [中文研究报告](docs/Sirius_AB_HST_CN.pdf)

**Status** — The 17 HST epochs and the synthetic joint fit have been tested. Live Gaia DR4 and Hipparcos retrieval and the real joint fit remain unverified. The 59.41-day HST peak is sensitive to a single observation. No planet detection or Gaia mass limit is claimed.

## Reproduce the pilot

Use Python 3.10+ in a clean directory. The offline modes do not need htof or network access after installing dependencies.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install numpy scipy astropy requests
python Sirius_joint.py test --null 200 --trials 32
python Sirius_joint.py hst
```

The short test uses artificial observations and checks parallax recovery. HST mode should give roughly 45.94 chi-square for 28 degrees of freedom and a strongest peak near 59.41 days. Each run overwrites files in its own MODE_results directory. Save copies before comparing assumptions.

## Obtain the satellite data

```bash
python -m pip install htof
python Sirius_joint.py fetch
python Sirius_joint.py --help
```

The script tries Gaia@AIP and ESA TAP, then HTOF for HIP 32349. If necessary export the printed queries as VOTable files A.vot and B.vot, and place the Hipparcos Java IAD file in hip/H032349.d. Check the Sirius A position match and B source 2947050466531873024. Inspect time origin, AL signs, flags, bias and per-transit uncertainty floors before fitting. Defaults are provisional.

Check the Hipparcos catalogue solution and residual convention. Only for a verified five-parameter reference run `python Sirius_joint.py fit --hip-model five`. For an orbital or acceleration solution reconstruct the removed extra AL motion in mas in hip_checked.txt row order, one value per line in hip_reference_mas.txt, then use `python Sirius_joint.py fit --hip-model restored`. Do not guess this correction.

## Interpretation

Inspect clean.csv and fit.json before using scan.csv or completeness.csv. The fit holds the 50.1284-year binary period fixed and uses separate Hipparcos position and proper motion. It does not exploit the full absolute position baseline. Perspective acceleration, light travel time and bright-source systematics need further work.

Circular injections randomize phase and orientation in the observed residuals. Recovery requires exceeding a global 1% false-alarm threshold and locating the injected frequency within half the inverse time span. M95 is a grid completeness threshold, not a posterior bound. The earlier report used a known-frequency criterion, so the two sensitivities differ. Check the linearized approximation with nonlinear refits before publication.

## References

- [Bond et al. 2017](https://arxiv.org/abs/1703.10625), Tables 2, 4 and 6. HST measurements embedded in the script use WFC3 averages.
- [Gaia nearest-star analysis](https://arxiv.org/abs/2612.03619) and [Gaia@AIP metadata](https://gaia.aip.de/metadata/gaiadr4/).
- [HTOF](https://github.com/gmbrandt/HTOF) for Hipparcos IAD.
