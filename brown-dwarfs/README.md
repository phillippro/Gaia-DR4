# Gaia-resolved brown dwarfs and their companions

[All Gaia DR4 projects](../README.md) · [ε Indi](../epsilon-indi/README.md) · [Survey report](moons/output/pdf/gaia-companion-search.pdf) · [Measurement catalogue](companion-data/README.md) · [Reproduction guide](REPRODUCE.md)

[HIP 66074 and G 255−34 B](hip-66074/) · Joint orbit fits, later Gaia predictions and satellite sensitivity tests

**No new satellite is securely detected.** The Gaia survey covers 132 ultracool components in 113 systems. The two-source analysis uses Gaia astrometry of both target and reference in 124 directions. The imaging and radial-velocity follow-up tests which object could produce a signal. The sample includes objects with uncertain substellar masses.

**研究结论**　用 Gaia DR4 检查 113 个系统中的 132 个超冷天体，其中 124 个搜索方向同时纳入目标和参考星的天测。结合视向速度及成像资料，尚无可信的新卫星探测。ε Indi 的三源分析同时使用 A、Ba、Bb。在周期固定为 100 天、暗伴星和圆轨道假设下，Ba 和 Bb 的 99% 质量上限分别为 1.46 和 1.63 个木星质量。小质量卫星仍可能漏检。

## Which body is moving?

The [joint exomoon search](evidence-survey/README.md) compares motion of the host star with motion of its companion. It covers [89 systems](evidence-survey/results/overview.csv), including 69 with Gaia astrometry of both sources. The samples overlap with the earlier Gaia survey above. Read the [report PDF](evidence-survey/REPORT.pdf) or [full analysis](evidence-survey/REPORT.md).

| Question | Where to look |
|---|---|
| What can the current results support in a paper? | [A&A article outline](exomoon-paper/README.md) · [Structured abstract](exomoon-paper/abstract.tex) · [Mass limits and spectral tests](exomoon-paper/output/pdf/diagnostics.pdf) |
| Does Gaia constrain a planet around HD 206893 A? | [Fit with 56 absolute positions of A](host-test-gaia/README.md) · [What simultaneous measurements can separate](evidence-survey/HOST_SUM.md) |
| How common could massive satellites be? | [Occurrence pilot](evidence-survey/population/README.md) · [Sample selection](evidence-survey/population/input/sample.csv) · [Conditional bounds](evidence-survey/population/results/population.csv) |
| Which observations could test the candidates? | [Three draft ESO programmes](evidence-survey/observing-proposals/README.md) · [Planning guide](evidence-survey/observing-proposals/output/pdf/guide.pdf) · [CD−35 2722 B](evidence-survey/observing-proposals/output/pdf/cd.pdf) · [HD 206893 pilot](evidence-survey/observing-proposals/output/pdf/pilot.pdf) · [HD 206893 monitoring](evidence-survey/observing-proposals/output/pdf/monitor.pdf) |
| How do I check the calculations? | [Reproduction instructions](evidence-survey/REPRODUCTION.md) · [Data sources](evidence-survey/SOURCES.md) · [Survey checksums](MANIFEST.sha256) |

The occurrence calculation uses 22 selected systems. Its upper limits depend on the assumed masses, periods and selection. Neither candidate is confirmed. The proposed observations are forecasts and the applications have not been submitted.

**联合分析**　89 个系统中，69 个同时有主星和伴星的 Gaia 天测数据。联合分析尚未确认新的系外卫星。发生率试算仅选用 22 个系统，所得上限取决于假设的质量、周期和样本选择。三份 ESO 观测申请均为草稿。

## Earlier Gaia survey and follow-up

| Question | Results and data |
|---|---|
| What can orbit ε Indi Ba or Bb? | [Three-source fit and noise tests](epsilon-indi-checks/README.md) · [Period-specific limits](epsilon-indi-checks/epsilon_indi_tests.csv) · [Blind simulations](epsilon-indi-checks/blind_trials.csv) |
| Which sources did Gaia resolve? | [Survey](moons/README.md) · [132 targets](moons/results/searched.csv) · [45 formal Gaia pairs](moons/results/gaia_pairs.csv) · [Mass assumptions](moons/HOSTS.md) |
| Which member moves? | [Two-source and relative fits](moons/RELATIVE.md) · [5,638 matched positions](moons/results/relative_visits.csv) · [Attribution tests](companion-data/results/attribution_survey.csv) |
| Do the predicted velocities and images agree? | [Follow-up results](companion-data/REPORT.md) · [Companion velocities](companion-data/results/companion_rvs.csv) · [Imaging](companion-data/results/imaging_positions.csv) · [Stellar nightly velocities](companion-data/results/primary_rvs.csv) |
| Which systems have mass constraints? | [Mass limits for nine hosts](companion-data/results/mass_limits.csv) · [Models, units and data credits](companion-data/METHODS.md) · [Earlier target selection](target-selection/README.md) |

[![Sensitivity to imaging data, error assumptions and period for ε Indi Ba and Bb](epsilon-indi-checks/epsilon_indi.png)](epsilon-indi-checks/README.md)

The 100-day limits are pointwise. With imaging restricted to the 32 published NACO positions, the same fit gives 1.48 and 1.68 Jupiter masses. Doubling all imaging errors gives 2.07 and 2.87. The [calibration checks](epsilon-indi-checks/README.md) describe the remaining uncertainty.

Download the checkout and open the [survey explorer](moons/results/explorer.html) or [measurement explorer](companion-data/REPORT.html) in a browser. Keep the adjacent tables and figures with the HTML files. Read Gaia source and transit IDs as strings. The same physical pair can contribute two search directions. Simulations in these directories quantify sensitivity under specific assumptions and do not measure a population frequency.

## Earlier catalogue study

### 低质量伴星下界能否排除双褐矮星？

[中文研究报告](study.pdf) · [原项目代码](Gaia_DR4_BD_audit/build.py)

旧筛选在主星小于 75 倍木星质量时有 13 个源，5 个伴星下界低于 10 倍木星质量。多颗主星采用同一质量假设，不能据此计算行星发生率。

历史数字来自 Gaia_DR4_BD_Candidates_CN.pdf 和 Gaia_DR4_BD_audit。这份早期简报未重新拟合观测。上方的新分析使用了逐历元天测和独立的观测资料。

#### 数据准备

从 NSS 质量表按 source_id 与 solution_type 联合匹配。保留 m2_lower、m2_upper 和空值，分别复现严格阈值与 0.075 太阳质量阈值。

#### 方法与对照

优先检查 J0835+0548、J0016−4056 的扫描覆盖。对 J2036+1051 同时拟合单源和双褐矮星光谱，改变年龄与光比，预测光心振幅。

#### 验收标准

给出逐源的质量假设、光比范围与双星替代模型。下界不能代替点估计。把样本数差异追溯到具体编号和质量单位。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [Gaia_DR4_BD_audit/build.py](Gaia_DR4_BD_audit/build.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。

## Original packages

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_BD_audit](Gaia_DR4_BD_audit/) | [README.txt](Gaia_DR4_BD_audit/README.txt), [build.py](Gaia_DR4_BD_audit/build.py), [queries.adql](Gaia_DR4_BD_audit/queries.adql) |
| [gaia_dr4_bd](gaia_dr4_bd/) | [gaia_dr4_bd.py](gaia_dr4_bd/gaia_dr4_bd.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
