# GD 66 | Gaia DR4 astrometry and pulsation timing

Can a single circular orbit explain the historical timing signal of the pulsating white dwarf GD 66 (WD 0517+307)? This research snapshot combines 430 along-scan CCD measurements in 49 Gaia transits with pulsation arrival times digitised from published figures.

**Preliminary result.** Gaia alone does not establish a planet. In the published candidate window, the early timing and Gaia comparison favours an intrinsic timing sinusoid over an orbital one by about 140 to 1 under the adopted priors. The later modes show different phases. A four-mode fit at 5.69 years gives conditional 95% upper limits of 1.48–1.58 seconds on the shared delay across three noise models, compared with about 4.81 seconds for the historical candidate. These are model-dependent results. The broader search is particularly sensitive to correlated timing noise.

![Timing data and conditional posterior](GD66_joint.png)

## Reproduce

Use Python 3.12 and Bash. The archived inputs support an offline run after installing the dependencies. Work in a fresh clone because the scripts replace generated tables and figures.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test_results.py
bash run.sh
```

The first check validates the supplied tables. The last command runs the full analysis and repeats the checks. Allow at least 1 GB free for temporary arrays. The scripts share source fragments, so keep their filenames and formatting intact.

| Question | Scripts | Results |
|---|---|---|
| What can the Gaia observations alone rule out? | analyze.py, check.py, figure.py | bounds.csv, recovery.csv, checks.csv |
| Does the early timing orbit predict the Gaia data? | joint.py, summarize.py, verify.py | summary10.csv, summary11.csv, verify.txt |
| Does a common delay persist across modes? | multi.py, robust.py, visualize.py | multi10.csv, multi11.csv, red.csv |

Read [the joint model guide](GUIDE.md) and [the astrometry notes](README.txt) for priors, units, weighting and injection tests. The 10 and 11 suffixes denote equal and inverse-variance transit weights, respectively.

![Gaia-only mass constraints](GD66_limits.png)

## Provenance and limitations

- Gaia source 3446909137068558464 from the [ESA Gaia Archive](https://gea.esac.esa.int/archive/). Credit ESA/Gaia/DPAC. The VOTable and source row retain their original data terms. The optional get.py retrieves archive responses separately.
- [Mullally et al. (2009), Fig. 5](https://arxiv.org/abs/0812.2951) supplies the early sequence. [Dalessio (2013), chapter 4](https://whitedwarf.org/theses/dalessio.pdf) supplies the four extended sequences. These datasets overlap. Fit them separately. The CSVs contain approximate values extracted from figure geometry. No source PDFs are included.
- [Earlier timing survey](https://arxiv.org/abs/0801.3104) and [prior astrometry of GD 66](https://academic.oup.com/mnras/article/424/1/519/1010159).
- The calculation assumes circular orbits and negligible companion light. The mode likelihoods omit cross-mode correlations. The quoted likelihood comparisons do not give probabilities of planet existence. Verify against original timestamps before publication.

## 中文说明

本项目检验 GD 66 的脉动计时信号能否由同一条圆轨道解释。运行上面的命令可重建天测质量上限、注入恢复实验和多模式联合拟合。早期和后期计时数据存在重叠，不能直接合并。计时点来自文献矢量图，正式发表前应核对原始时间戳，并检验模式间相关噪声和偏心轨道。
