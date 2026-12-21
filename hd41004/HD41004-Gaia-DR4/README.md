# HD 41004 Ab · Gaia DR4 and CORALIE

Can a two-source image fit preserve the motion expected from a planet near 963 days in a blended binary? This preliminary study follows Gaia source `4794830231453653888` through image fitting, empirical point-spread function (PSF) calibration, joint radial velocity (RV) and astrometric inference, and paired image injections.

[Student guide, 16 pages](HD41004_Gaia_DR4_Student.pdf) · [Posterior summary](HD41004_Joint/summary.csv) · [Injection results](HD41004_recovery/all_direct.csv) · [Boundary tests](HD41004_recovery/boundary.csv)

## What the pilot establishes

The median projected response was **97.6%** across 392 paired injections into 371 CCD windows from 42 transits. This measures the gain for a known signal. The astrometry alone does not independently identify a 963-day planet.

The free-period joint fit used 149 CORALIE velocities of A. Its median companion mass is **3.31 Jupiter masses** (16th–84th percentiles 2.63–4.59) and folded inclination is **66.7°** (46.1–82.8°). These depend on the assumed stellar mass, RV trend and astrometric nuisance model.

**The 5.88 Jupiter-mass figure is a conditional posterior percentile.** At that injected mass, 170/200 white-noise and 169/200 grouped-noise upper bounds covered the input mass. The trials reuse observed RVs, selection and image noise. They test conditional performance and cannot establish a universal 95% exclusion. The 32 zero-mass labels in the direct table encode prescribed nonzero amplitudes.

![Image injection and recovery diagnostics](HD41004_recovery/HD41004_recovery.png)

## Reproduce the analysis

Run `python3 verify.py` from the project root with Python 3.10+ to check the archived sample counts, centroid agreement, posterior quantiles, gain and boundary statistics. This uses the standard library and takes no network access.

For reruns, use a fresh working copy on Linux with Bash and g++. Scripts write into their working directories and can replace archived results. The recovery stage uses seven forked workers and generates additional simulation banks. Run the stages separately if only one part is needed.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python reproduce.py
(cd HD41004_images && python run.py && python twoD.py && python sensitivity.py && python figure.py)
(cd HD41004_Empirical_PSF && bash run.sh)
(cd HD41004_Joint && bash run.sh)
(cd HD41004_recovery && bash run.sh)
```

| Stage | Inputs and interpretation |
|---|---|
| [Catalogue pilot](HD41004/README.txt) | 43 transits. Compare the fixed trial to the period scan. |
| [Image fitting](HD41004_images/README.txt) | Match windows and compare analytic one- and two-source centroids. |
| [Empirical PSF](HD41004_Empirical_PSF/README.txt) | Nine training stars and three held out. Normalized controls are included. Raw control downloads are optional. |
| [Joint inference](HD41004_Joint/README.txt) | Inspect seed sensitivity, the independent integration and the fixed-period alternative. |
| [Recovery](HD41004_recovery/README.txt) | Compare the proxy Gaia anchor and geometric displacement. Inspect effective sample sizes before interpreting tails. |

Each stage ships with frozen inputs. To propagate a changed fit, transfer the updated matched2D.csv from the image stage to the empirical stage. Copy emp_centroids.csv, image_q_centroids.csv and variants.csv into the joint directory, keeping transit order fixed. Refresh the first two files, controls.npz and profiles.npz in recovery, and transfer rv3_15.npz and rv3_42.npz from the joint stage. Recheck IDs and dimensions when changing selection. The regression targets in verify.py apply to the original snapshot.

## Next experiment

Fit a common binary orbit to relative astrometry, component RVs and Gaia along-scan measurements. Link the stellar acceleration and RV drift through that orbit. Include B's short-period companion where relevant, propagate the predicted separation into each window fit and marginalize over calibration uncertainty. Repeat injections with independent noise and refit low effective-sample-size cases. The coupled dynamical model remains future work.

## Data and references

This work has made use of data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/web/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. The stage notes record archive queries and product identifiers for the 18 December 2026 snapshot.

CORALIE RVs come from Zucker et al. (2004), A&A 426, 695, Table 2, via [CDS/VizieR](https://doi.org/10.26093/cds/vizier.34260695). See [Qin et al. (2025)](https://arxiv.org/abs/2507.10653) for dynamical context. Cite the original data providers and respect their terms when reusing the data.
