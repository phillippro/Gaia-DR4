# Flare echoes in AU Microscopii

A reproducible pilot search for reflected flare light from AU Mic b, AU Mic c and the debris disk. The analysis combines NASA TESS photometry of TIC 441420236 in sectors 1, 27 and 95 with Las Cumbres Observatory observations on 27 and 29 July 2025.

**No robust echo was detected.** The apparent disk signal depends on the treatment of intrinsic flare decay. The U-band data resolve additional activity, but allowing independent decay times removes most of the gain from a shared timescale. Signed echo coefficients are diagnostics and cannot be interpreted as albedos.

[中文研究报告，19 页](AU_Mic_TESS_Echo_CN.pdf) · [TESS 数据说明](README.txt) · [LCO 图像与测光复现](README_LCO.txt)

![TESS and U-band light curves on 29 July 2025](joint.png)

## Reproduce

Use a fresh checkout with Python 3.12. Run from the repository root. Scripts overwrite generated tables and figures, so use a separate working copy for experiments.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
python july27.py
python joint.py
```

The two commands reproduce the ground-based analysis using the included TESS light curves and extracted photometry. Compare the generated joint.csv with the committed version. The power lines in the console give model index, null threshold, injected coefficient and recovery fraction.

For the full TESS analysis run `bash run.sh` separately. The blind injection study uses eight workers. The sample contains 80 flare candidates and 33 selected planetary windows. See the report for selection effects, kernel normalization and nuisance models.

| Question | Inputs or outputs |
|---|---|
| Which flares and orbits? | flares.csv, scores.csv |
| How sensitive is the planetary search? | planet_recovery.csv, blind_scores.csv |
| Does the disk signal persist? | mask_audit.csv, drop_groups.csv, sector_cv.csv |
| Does color resolve the ambiguity? | phot.csv, joint.csv, profile.png |

## Data and attribution

TESS SPOC products from NASA and MAST/STScI are included with archive URLs and SHA-256 digests in sources.txt. This work makes use of observations from the Las Cumbres Observatory global telescope network. Programs LCO2025A-002 and LCO2025A-004 contributed 244 calibrated images. Only derived photometry and frame identifiers are included for LCO. Optional pixel extraction requires about 6 GB of downloads and is documented in README_LCO.txt.

Archive checks are limited to public products and the target names and windows queried. The report gives the scientific references and caveats. This is exploratory research. No software license has been selected.
