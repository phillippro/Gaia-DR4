# HD 4113 b and C · Gaia DR4 and Hipparcos

[All projects](../README.md) · [Student Letter and research plan](student/README.md) · [Gaia profiles and simulations](calibration/README.md) · [Joint orbit guide](calibration/inference/README.md) · [中文研究简报](study.pdf) · [原项目代码](HD4113_DR4/fit.py)

HD 4113 A hosts an eccentric planet and a directly imaged outer companion. How much can the Gaia scans tell us about the inner orbital plane, and how does the inferred motion of the outer companion depend on the imaging measurements?

用公开数据可复验两个问题。首先在固定视向速度轨道模板的条件下，检验 Gaia 是否支持近乎正对观测者的轨道。随后将 97 条校准后的 Hipparcos 一维观测、679 条 Gaia CCD 观测、459 条公开视向速度及四个已发表的成像和干涉测量位置联合拟合。下列两套流程均无需课题组的非公开视向速度。

## Student investigation · Kozai–Lidov cycles in HD 4113

[Draft Letter](student/HD4113_Letter.pdf) · [Student guide](student/Student_guide.pdf) · [Notebook](student/guide/Investigate.ipynb) · [HARPS observing note](student/harps/HD4113_HARPS_forecast.pdf) · [Reproduce the four fits](student/README.md)

Can C drive the extreme eccentricity of b? In [one million years of backward integrations](student/DYNAMICS.md), 69.6% of states from the remeasured SPHERE fit and 49.8% from the literature fit sustain periapse libration. Only 1.9% and 3.5% reach eccentricity below 0.1. These conditional calculations leave the origin of b’s eccentricity open.

The remeasured H2 positions favor increasing position angle for C. The published SPHERE pair favors decreasing position angle. With all SPHERE positions withheld, the orbit predicts 37.25° in July 2016, close to the remeasured 37.91°. The [student project](student/guide/Research_plan.md) tests the camera orientation independently and asks how the Gaia noise model affects the mutual inclination. The Letter is a working draft.

The [HARPS forecast and code](student/harps/README.md) compare new velocities with a new relative position of C. Four nights in September and October 2027 could halve the uncertainty in the time of periastron. Relative astrometry is much more informative for distinguishing the two sky tracks under the stated assumptions.

[学生研究指南](student/Student_guide.pdf)首先检验褐矮星 C 能否通过 Kozai–Lidov 机制激发内行星 b 的偏心率。回溯一百万年，重新测量和文献两组轨道样本中，近心点幅角持续振荡的比例分别为 69.6% 和 49.8%，而曾达到低偏心率（小于 0.1）的比例仅为 1.9% 和 3.5%。现有结果尚不能确定 b 的初始偏心率。随后可以检验 2016 年 SPHERE 方位角相差 3.39° 的原因。四组拟合共用相同的视向速度、Hipparcos、Gaia 和 GRAVITY 数据。仅替换该晚的方位角会使外轨道倾角更接近 90°。用两个已发表的位置替代全部四个重测位置后，推断的天球运动方向才会反转。学生可先用[笔记本](student/guide/Investigate.ipynb)复核角度，再检验定向标定和轨道互倾角。

[HARPS 观测预报](student/harps/README.md)显示，在假定的噪声条件下，2027 年 9 月底至 10 月初四晚的视向速度测量可将过近心点时刻的不确定度从约 3.2 小时降至 1.6 小时。区分两种天球运动方向仍应优先考虑新的相对天体测量。

## 1. Gaia inclination experiment

From `hd4113/`, run

```sh
python3 -m pip install -r requirements.txt
./calibration/run.sh
```

The script downloads the [ESA epoch VOTable](https://gea.esac.esa.int/data-server/data?ID=5000774703569900800&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA), checks the file, runs the tests and rebuilds the figures under `calibration/work/run/`. Set `OFFLINE=1` to use the cache. Compare with the [reference outputs](calibration/results/).

The 77 selected transits strongly disfavor a 6.5° inclination under all tested fixed RV templates. The pilot template gives a profile minimum at 33.5° with independent 30 μas errors. The evidence against an edge-on orbit depends on how nearby scans share errors. The [observed profiles and recovery tests](calibration/README.md) distinguish fitted inclinations, simulated recovery rates and uncertainty in the noise assumptions. A profile minimum for a fixed template can differ from a marginal posterior median in the joint fit.

![Observed Gaia profiles, simulated recovery and edge-on tests](calibration/results/calibration.png)

## 2. Joint orbit fit with public data

Start in `hd4113/` with Python, curl and a C++17 compiler. The first command below installs the dependencies for the public sampler. The download includes the 332 MiB ESA Hipparcos archive. Keep the cache for subsequent runs.

```sh
cd calibration
python3 -m pip install -r posterior/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
sh inference/build.sh
python3 coralie/published.py --fetch
python3 coralie/published.py --sample --workers 4
```

The [public workflow](calibration/coralie/published.py) checks the Hipparcos frame correction against each original scan before sampling. It uses the published SPHERE and GRAVITY positions, CORALIE DR1 and public HIRES data. The first invocation prepares and tests the model. The second uses the cache for a full posterior calculation. Run without flags for the offline checks alone. See the [joint orbit guide](calibration/inference/README.md) for the data inventory, uncertainties, diagnostics and alternative reductions.

## Other experiments

- [Frame calibration](calibration/posterior/GRAVITY.md) explains the 22° control field and sign convention. The [earlier sampler](calibration/posterior/README.md) and [two-companion pilot](calibration/README.md#optional-two-companion-fit) describe older input selections.
- [Orbital dynamics](calibration/dynamics/README.md) includes synthetic tests, secular evolution, direct integrations and limits of the forecasts.
- The [original pilot](HD4113_DR4/fit.py) requires separately authorized velocities. Keep all local data, generated chains and restricted results outside version control in `calibration/work/`. The optional extended runs in the joint orbit guide have additional input requirements.

## 低倾角轨道是否经得住仪器拆分？

[中文研究报告](study.pdf) · [原项目代码](HD4113_DR4/fit.py)

历史报告在固定 RV 相位后不支持内行星约 6.5 度的低倾角解。外伴星造成的慢变曲率也会改变内轨道估计。

历史数字来自 HD4113_DR4_Student_Report.pdf 第 1 页及 fit.py。这些数字沿用历史报告，新的档案复验方法见上文。

### 原始先导分析的数据准备

将 epoch.xml 与获授权的 HD4113_PFS.vels 放在工作副本。检查 fit.py 读取的其他 RV 路径和时间零点。没有 PFS 时必须显式移除整组似然与零点。

### 方法与对照

拟合每台仪器的偏置和额外散布。先使用外轨道趋势，再用成像相对位置约束完整外轨道，比较两种处理下内行星的倾角剖面。

### 验收标准

逐仪器留出，报告低倾角解相对最佳解的卡方差及近星点附近残差。若差异仅由某仪器驱动，优先排查光谱混合和零点。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [HD4113_DR4/fit.py](HD4113_DR4/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。
