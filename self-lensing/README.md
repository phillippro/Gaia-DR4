# 双星自透镜 · Gaia DR4 self-lensing

[项目总表](../README.md) · [中文研究简报](study.pdf) · [中文复算与数据说明](README_zh.md) · [覆盖率结果](results/coverage.csv)

Gaia 在双星前合相时看到了什么？这个先导项目把 Gaia DR4 的实际测光时间与双星星历匹配，检查致密伴星经过亮星视圆面时的采样覆盖与理想信噪比。研究对象是同一双星内的引力放大。有关前景星与背景星的近遇预报，见 [microlensing](../microlensing/)。

This pilot checks whether Gaia observed a binary during a predicted self-lensing pulse. It uses the actual DR4 G-band visit times, two published white dwarf binaries and 30,000 orbital draws for TIC 119830871. The three systems illustrate selection effects. The results give sampling probabilities and ideal signal-to-noise estimates only. No new detection is claimed.

## Run offline

All example inputs are included. From the repository root, use Python 3.12 in a virtual environment.

```bash
cd self-lensing
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test_pilot.py
python check_windows.py
```

The test runs in a temporary directory and compares all five generated tables with the committed reference tables. The last command regenerates the CSV files in `results/`. Keep Gaia source and transit IDs as integers or strings.

## What the pilot found

| Target | Gaia G records | Closest visit relative to predicted pulse centre | Full pulse duration | Interpretation |
| --- | ---: | ---: | ---: | --- |
| [TIC 119830871](results/TIC119830871_visits.csv) | 141 | −0.98 h | 2.09 h | 38.42% joint probability of a crossing and a sampled pulse under the Gaia orbit posterior |
| [SLB5 · TIC 272090787](results/SLB5_visits.csv) | 84 | −38.23 h | 4.78 h | No visit inside the nominal pulse |
| [SLB6 · TIC 382044802](results/SLB6_visits.csv) | 82 | −12.42 h | 5.80 h | No visit inside the nominal pulse |

The first row uses the Gaia astrometry and radial velocity posterior, with duration conditional on a disk crossing. The corresponding probability conditional on crossing is 52.02%. Reweighting by the five-pixel TESS photometry gives a joint probability of 6.18%. This alternative is sensitive to photometry extraction. The two controls use one published ephemeris each. Their nominal windows provide a timing check.

The [nine AF samples](results/TIC119830871_nearest_AF.csv) from the closest TIC 119830871 visit span about 39 seconds. Count them as one visit. A real event search also needs photometric quality filtering, activity and blending models, exposure-level signal injections and control ephemerides.

## Continue the analysis

- [check_windows.py](check_windows.py) converts the Gaia times to BJD TDB minus 2,457,000 and projects each orbit onto the measured epochs. The RVS data check the sign of the conjunction for SLB5 and SLB6.
- [data/targets.csv](data/targets.csv) identifies the input files, nominal orbit parameters and Gaia DR4 G-band error adjustments. The posterior file takes precedence over the placeholder orbital columns for TIC 119830871.
- [Input schema, limitations and credits](README_zh.md) cover the DataLink products, the ESA/Gaia/DPAC error tables, the orbital draws and the adopted literature ephemerides.

Observations from ESA/Gaia/DPAC are subject to the [Gaia data licence](https://www.cosmos.esa.int/web/gaia-users/license). The SLB5 and SLB6 reference solutions come from [Kawahara et al. 2026](https://arxiv.org/abs/2612.16695) and their [analysis repository](https://github.com/HajimeKawahara/GaiaTessSLB).
