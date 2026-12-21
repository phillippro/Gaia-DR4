# LTT 1445 ABC | Gaia DR4, HST and JWST astrometry

An exploratory three-body analysis of LTT 1445 ABC. Can the resolved BC subsystem account for the curvature of A? What sensitivity remains to another companion?

[中文研究报告 / Research report (PDF)](docs/Gaia_DR4_HST_JWST_LTT1445_CN.pdf) · [Relative positions](results/epochs.csv) · [Posterior summaries](results/posterior.csv) · [Injection results](results/injection.csv)

本仓库提供 LTT 1445 三星的单帧 PSF 测量、Gaia 过境合并、三体积分、自由偏心率采样和残差检验。报告前八页为本项目，后十二页保留了较早的全天样本筛选背景。可先运行 `bash run.sh check` 离线验证，再运行 `bash run.sh full` 重新采样。原始影像下载和重新测量使用 `bash run.sh raw`。

![HST and JWST cutouts of BC at four epochs](docs/pixels.png)

## Results and limits

With 249 accepted Gaia transits of A, B and C and six groups of relative positions from 13 exposures, the known triple accounts for A's curvature within the adopted errors. Its along-scan residual RMS is about 0.066 mas. The 2–30 yr template search finds no significant additional signal. Sensitivity depends on orbital orientation, scanning cadence and the assumed noise.

The inner period near 52 yr and low eccentricity are provisional. Check earlier speckle measurements and component assignments before interpreting the discrepancy with Winters et al. (2019). Outer orbital solutions have long tails and line-of-sight ambiguities. Literature-informed mass priors, conservative imaging uncertainties, saturation and incomplete chain mixing limit inference. No RVs are fitted. The injection fractions describe local template detection in simulated white noise. They do not establish exclusion limits.

![Gaia along-scan residuals](docs/al.png)

## Run on Linux

Python 3.12, Bash and a C++ compiler supporting C++17 are recommended. The dependency file records versions from the analysis environment.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash run.sh check
```

| Command | Inputs and output |
| --- | --- |
| `bash run.sh check` | Offline. Compile the integrator, optimize a reference fit and check 76/92/81 transits, 13 retained exposures, six imaging groups and A's residual RMS. |
| `bash run.sh full` | Offline. Run the check and nine MCMC ensembles, quadrant tests, posterior summaries, residual scan and injections. |
| `bash run.sh raw` | Fetch three Gaia epoch tables and 22 MAST products, remeasure the images, run the full analysis and regenerate the figures. Allow several GB of disk space. |

Run one command at a time. All generated files are in `work/`. Save that directory elsewhere before rerunning if you need to preserve results. The reference outputs under `results/` remain unchanged. The raw route checks the archive hashes in [manifest.csv](data/manifest.csv). A changed calibration product requires review. The centering windows and PSF templates in this project are specific to these exposures.

## Reproducibility

- `data/A.txt`, `B.txt` and `C.txt` contain years relative to J2017.5, sine and cosine of scan angle, along-scan parallax factor, motion-subtracted position in mas, formal uncertainty in mas and CCD count. See `src/prep.py` for the subtracted motion.
- `data/frames.csv` gives zero-based detector coordinates, B−A and C−A east/north offsets in mas and a window sensitivity diagnostic. A is the template anchor for JWST. Reject shifts of 4 mas or more. The F444W frames and one edge frame are excluded before PSF fitting.
- `src/body.cpp` integrates stellar positions. `src/fit.py` projects them onto the Gaia scans and profiles common astrometric terms. `src/launch.py` samples state vectors with both eccentricities free and a heuristic outer-pericenter cut. The P and N labels distinguish initial line-of-sight velocity branches. Blind fits project out additional quadratic and cubic terms for A. See the report for priors.
- Saved chains have axes step, walker and state. Columns contain the three stellar masses in solar units, four relative sky positions in mas, four relative velocities in mas/yr, B−A and C−B line-of-sight position/velocity pairs in au and au/yr, then two acceleration terms in mas/yr² for extended runs. The first 200 of 400 saved steps are discarded. Reruns use fixed seed 41. The original ensembles used a mix of seeds, so expect differences in quantiles, especially for the outer period.
- The scan in `src/scan.py` linearizes around a regularized P solution. The simulated threshold accounts for the period search. Injections check the closest trial period and do not require correct orbit recovery.

## Data and references

[ESA Gaia Archive](https://gea.esac.esa.int/archive/) · [MAST](https://mast.stsci.edu/) · [Winters et al. 2019](https://doi.org/10.3847/1538-3881/ab364d) · [Zhang et al. 2024](https://doi.org/10.3847/1538-3881/ad1189)

This study uses data from ESA's Gaia mission processed by DPAC and HST and JWST observations obtained from MAST at STScI. Consult the archive acknowledgments and observation metadata when publishing. This repository includes derived measurements, code and the report. Original FITS files and chains are retrieved or regenerated locally.
