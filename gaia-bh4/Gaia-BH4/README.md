# Gaia BH4 and relativistic precession in Gaia binaries

Can a near-circular orbit reveal apsidal motion? This project combines Gaia DR4 astrometry and radial velocities with TESS photometry of **Gaia BH4** (TIC 245342563, Gaia source 6081751760764752640). It includes comparison fits for BH1 and BH22 and simulations of RV follow-up.

**Main result.** The BH4 eccentricity is consistent with zero. The nominal run gives a 95th percentile of 0.0136, rising to 0.0396 when a shared third harmonic is allowed. The distinction matters because the argument of periapsis becomes undefined in the circular limit. The tidal, rotational and relativistic rates are model predictions. The data do not establish a measurement of relativistic advance.

[中文研究报告 · BH4 与 TESS](docs/BH4_TESS_Gaia_CN.pdf) · [三目标联合拟合](docs/Gaia_BH_1PN_CN.pdf) · [观测模拟](docs/Gaia_BH_Relativity_CN.pdf)

![TESS light curves folded by sector and the fitted BH4 model](docs/phase.png)

## Run a first check

Use Linux, Python 3.12, Bash and g++. Run the commands from the repository root. The check compiles three native libraries, compares relativistic orbits with numerical integrations, verifies the injection weights and tests five photometric likelihoods. It works offline once dependencies are installed.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash check.sh
(cd bh4 && OPENBLAS_NUM_THREADS=1 python joint.py base 71 >base71.log)
```

The last command runs 40 walkers for 1,700 steps and writes a thinned chain to `bh4/base71.npy`. Compare it with the saved run using the same thinning. The log prints quantiles before thinning.

```python
import numpy as np
q = np.load("bh4/base71.npy")
print(np.percentile(np.hypot(q[:, 2], q[:, 3]), [50, 95]))
# Approximately 0.00662 and 0.01361
```

## Reproduce each analysis

Run long jobs in a fresh copy. Some scripts regenerate tracked tables. See each directory's README for parameter definitions, exact commands and assumptions.

| Directory | Inputs and calculation | Results |
|---|---|---|
| [joint](joint/README.txt) | BH1, BH22 and BH4. Local orbital posteriors, bridge sampling and likelihood reweighting for the 1PN model. | [Conditional evidence](joint/evidence.csv) and [credible intervals](joint/credible.csv) |
| [injection](injection/README.txt) | BH22 and BH4. Draws from the earlier astrometry and RV fits, with season sampling, noise trials and nonlinear checks. | [Recovery thresholds](injection/threshold.csv) and [validation](injection/validation.csv) |
| [bh4](bh4/README.txt) | 103 along-scan transits and 26 Gaia RVS epochs, plus eight TESS sectors with 96 phase bins each. No ground RVs enter this fit. | [Posterior summaries](bh4/results/stats.csv) and [model comparison plot](docs/hist.png) |

- Run `bash bh4/run.sh` to repeat the 20 fits using frozen phase bins. Use `bash bh4/run.sh --raw` to fetch QLP SAP light curves and 9 × 9 pixel cutouts, rebuild phase bins, and generate diagnostic figures. Sectors are 11, 37, 38, 64, 99, 100, 101 and 102. Results appear in bh4. The original summaries remain under bh4/results.
- To refresh Gaia inputs, run `python fetch.py` inside joint. Compare the downloaded VOTables in refetch with data before replacing the originals. Run `python prep.py` there and copy regenerated a4 and v4 into bh4. Rebuild the libraries in their respective directories. The injection and joint kernels have different conventions.
- The injection inputs predate TESS. To update the simulations with a new joint fit, copy the four matching 101 and 252 NPZ files from joint to injection. The BH4 photometric chain uses a different parameterization and would require a new mapping and a model of classical precession before use in those simulations.

## Interpretation and provenance

The 5σ criterion in the simulations refers to a signed local statistic under assumed noise. Recovery depends on cadence, eccentricity and covariance. It does not establish a 5σ detection or uniquely attribute apsidal motion to gravity. The BH4 fit uses an approximate ellipsoidal model, aligned spin, equilibrium tides and a smoothed small-lens prescription. Rotation and the apsidal constant remain prior sensitive. Compare relative evidence only between models with identical observations and compatible nuisance priors.

This work uses data from [ESA Gaia](https://www.cosmos.esa.int/web/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for DPAC has been provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. See the [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits) and [archive](https://gea.esac.esa.int/archive/).

TESS data are provided by NASA and obtained via MAST, including [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) and [TESSCut](https://mast.stsci.edu/tesscut/). Funding for the TESS mission is provided by the NASA Science Mission Directorate. Ground RV sources are [Nagarajan et al., Table 3](https://arxiv.org/abs/2312.05313) and the [Gaia binary study, Table D.1](https://arxiv.org/abs/2612.04279). Cite the original data products and publications when using the results.
