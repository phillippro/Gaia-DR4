# Companion orbits and migration experiments in HAT-P-7

## 论文初稿与博士后接续任务 · Manuscript and postdoctoral handoff

**2026-12-25** · [论文初稿 / Paper](paper/output/pdf/HAT-P-7-draft.pdf) · [LaTeX 源文件 / Source](paper/manuscript.tex) · [博士后指南 / Postdoc guide](POSTDOC.md) · [指南 PDF / Printable guide](paper/output/pdf/HAT-P-7-postdoc.pdf) · [重现步骤 / Reproduction](paper/README.md)

**结论**　对相同的内侧三体初始条件，加入远距伴星 B 后，200 万年内因瓦解或逃逸而损失的行星增多。基准样本由 32 颗升至 58 颗，另一次独立抽样由 39 颗升至 69 颗，每组各含 96 对。两组热木星存留数的变化方向相反。现有结果不足以确定 B 是否提高热木星的存留率，也不能据此还原 HAT-P-7 b 的形成史。

**博士后第一步**　在本目录运行 `python3 paper/analysis/products.py`，用公开的模拟记录核对表格。再按[指南](POSTDOC.md)独立复算，核对观测数据来源，并在新计算前确定样本、终点、精度及经费。原有的 192 条轨道教学材料保留在下方，属于更早的实验。

**Start here.** The [six-page guide](POSTDOC.md) sets out the first two days of work, the observational checks and a proposed follow-up experiment. The [draft](paper/) tests early loss and survival in simulated systems. The KPF orbit library is exploratory. No new orbit, astrometric detection or tidal decay has been measured here. The paper awaits scientific review and authorship decisions.

From this directory, both commands run offline with standard Python 3.9 or later.

```bash
python3 paper/analysis/products.py
python3 -m unittest discover -s paper/analysis -q
```

The public tables and input states support these checks. The older [192-trajectory project](HAT-P-7_Postdoc_EN_192/) used a different sample. Keep those results separate.

## 学生复验任务

[代码检查入口](HAT-P-7_NRM_analysis/fit.py) · [报告索引](../README.md)

先复现近邻成像约束。将同一批 192 条初始轨道分别置于含与不含远距 B 星的模型，逐轨配对记录极端偏心率、潮汐俘获和抛射。改变时间步长后复核边界案例，分开报告数值失败和未迁移。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [HAT-P-7_NRM_analysis/fit.py](HAT-P-7_NRM_analysis/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。

**复验进展**　[近邻成像复验](recheck/README.md)和[逐轨动力学对照](direct/README.md)使用可核验的 KPF 试验样本。基准组含 24 套轨道，每套取 4 组初始相位，分别加入或移除 B 星，共 96 对、192 条轨迹。独立重抽样另列。原始非 KPF 加权轨道表仍缺失。

**主要结论**　B 星可使中间伴星 c 的近心距减小，进而使行星 b 达到极高偏心率。在初始近心距大于 10 au 的 52 对轨道中，含 B 星时有 28 条越过该阈值，不含 B 星时为 0 条。随后有 24 条轨道上 b 的偏心率超过 0.9，这 24 颗行星在 200 万年内全部遭到潮汐瓦解或逃逸。两种步长的后续积分均表明，在全部 96 对轨道中，200 万年时仍为热木星的行星在不含与含 B 星两组中分别为 2 颗与 1 颗。现有样本没有显示 B 星提高热木星存留率的确凿证据。

**与观测的比较**　五组计算均显示加入 B 星后行星损失增多。200 万年时各组共记录到 12 次热木星存留，均为顺行。唯一一次逆行热木星形成于考虑所有天体相对论修正的计算中。当时主星自转轴与行星轨道角动量的夹角约为 108°，但公转周期仅 1.393 天，比观测值短 36.8%。提高积分精度后未能重复这一逆行结果。不同试验重复使用了部分初始条件，不能把它们简单合并来估计形成概率。[周期与倾角对照图](direct/results/period-tilt.png)

**形成与存留**　[俘获后](direct/results/host_states.tsv)将主星潮汐时间滞后减至原来的十分之一，这条逆行轨道可存留至 200 万年，周期为 1.318 天，倾角为 107.45°。若[从初始时刻](direct/results/start_comparison.tsv)就采用较弱的主星潮汐，两种精度下均未形成热木星。

[All projects](../README.md)

**December 2026** · [Direct integrations and conclusions](direct/README.md) · [Research note](direct/output/pdf/HAT-P-7-direct.pdf) · [Matched pairs at 2 Myr](direct/results/pairs_2myr.tsv) · [Paired figure](direct/results/paired.png) · [Reproduce the results](direct/REPRODUCE.md)

**Adding B increased planet losses. The experiment gives no convincing evidence that B left more hot Jupiters at 2 Myr.** Of 96 pairs, 32 planets were lost without B and 58 with B. A planet first reached a hot-Jupiter orbit twice on each side. At 2 Myr, two remained without B and one with B. The change with B was −1.04 percentage points, with a 95% bootstrap interval of −4.17 to +2.08 points. The calculation resampled whole orbital draws. Both step sizes agreed on the four post-entry outcomes.

Of the 52 pairs starting with c's pericentre above 10 au, c crossed that threshold in 28 runs with B and none without B. Planet b then reached eccentricity above 0.9 in 24 of those 28 runs. All 24 planets were lost by 2 Myr. The four baseline hot-Jupiter entries began with c already inside 10 au at pericentre. All four were prograde. [Counts by age](direct/results/census.tsv) · [Paired contrasts](direct/results/agreement_contrasts.tsv) · [Timing of losses](direct/results/loss-history.png)

Both baseline hot Jupiters formed with B crossed the disruption boundary by 3.04 Myr. Of the two formed without B, one crossed it at 7.11 Myr. The other lasted to 10 Myr with a 5.227-day period and 20.1° spin-orbit angle. [Individual trajectories and survival](direct/results/survivors.tsv)

Across the five experiments, adding B increased losses by 19 to 30 planets per 96 pairs at 2 Myr. The hot-Jupiter count changed by between −1 and +2. All 12 surviving outcomes were prograde. The sole retrograde entry in these experiments had a period 36.8% shorter than observed and did not recur in four tighter reruns. [Period and tilt comparison](direct/results/period-tilt.png)

The retrograde planet was disrupted at 1.364 Myr under the original stellar tide. Reducing the stellar time lag tenfold [after capture](direct/results/host_states.tsv) kept it retrograde at 2 Myr with a period of 1.318 days and a tilt of 107.45°. Starting with that weaker tide [from 3 au](direct/results/start_comparison.tsv) gave no hot Jupiter at either tested precision. These checks condition on one selected pair.

The [Keck imaging and Newtonian checks](recheck/README.md) came first. The direct calculation restarts every pair from the same initial orbits, with spin tides and relativistic precession active from time zero. Each main calculation has 24 orbital draws and four phase choices per draw, giving 96 pairs or 192 trajectories. The separate replication uses 96 fresh draws. All new results are conditional on the exploratory KPF sample. We [recovered all 192 earlier outcome labels](direct/earlier.md) from the original report. The original non-KPF initial conditions are absent from this checkout.

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HAT-P-7_NRM_analysis](HAT-P-7_NRM_analysis/) | [fit.py](HAT-P-7_NRM_analysis/fit.py), [blind.py](HAT-P-7_NRM_analysis/blind.py), [cal.py](HAT-P-7_NRM_analysis/cal.py), [check12.py](HAT-P-7_NRM_analysis/check12.py), [download.py](HAT-P-7_NRM_analysis/download.py) |
| [HAT-P-7_Postdoc_EN_192](HAT-P-7_Postdoc_EN_192/) | [README.txt](HAT-P-7_Postdoc_EN_192/batch/README.txt), [README.txt](HAT-P-7_Postdoc_EN_192/cascade/README.txt), [README_JOINT.txt](HAT-P-7_Postdoc_EN_192/joint/README_JOINT.txt), [run.py](HAT-P-7_Postdoc_EN_192/cascade/run.py), [requirements.txt](HAT-P-7_Postdoc_EN_192/requirements.txt) |
| [HAT-P-7_cascade](HAT-P-7_cascade/) | [README.txt](HAT-P-7_cascade/README.txt), [run.py](HAT-P-7_cascade/run.py), [bridge.py](HAT-P-7_cascade/bridge.py), [check.py](HAT-P-7_cascade/check.py), [compare.py](HAT-P-7_cascade/compare.py) |
| [HAT-P-7c_Bayesian](HAT-P-7c_Bayesian/) | [NOTES.md](HAT-P-7c_Bayesian/NOTES.md), [bayes.py](HAT-P-7c_Bayesian/bayes.py), [combine.py](HAT-P-7c_Bayesian/combine.py), [data.py](HAT-P-7c_Bayesian/data.py), [engine.cpp](HAT-P-7c_Bayesian/engine.cpp) |
| [HAT-P-7c_DR4](HAT-P-7c_DR4/) | [README.md](HAT-P-7c_DR4/README.md), [get.py](HAT-P-7c_DR4/get.py), [test.py](HAT-P-7c_DR4/test.py), [data.py](HAT-P-7c_DR4/data.py), [epoch.py](HAT-P-7c_DR4/epoch.py) |
| [HAT-P-7c_KPF](HAT-P-7c_KPF/) | [START.md](HAT-P-7c_KPF/START.md), [NOTES.md](HAT-P-7c_KPF/NOTES.md), [basic.py](HAT-P-7c_KPF/basic.py), [comb.py](HAT-P-7c_KPF/comb.py), [combine.py](HAT-P-7c_KPF/combine.py) |
| [HAT-P-7c_analysis](HAT-P-7c_analysis/) | [README.txt](HAT-P-7c_analysis/README.txt), [ao.py](HAT-P-7c_analysis/ao.py), [aotest.py](HAT-P-7c_analysis/aotest.py), [cal.py](HAT-P-7c_analysis/cal.py), [cp.py](HAT-P-7c_analysis/cp.py) |
| [HAT-P-7c_joint_NRM](HAT-P-7c_joint_NRM/) | [README_JOINT.txt](HAT-P-7c_joint_NRM/README_JOINT.txt), [NOTES.md](HAT-P-7c_joint_NRM/NOTES.md), [audit.py](HAT-P-7c_joint_NRM/audit.py), [combine.py](HAT-P-7c_joint_NRM/combine.py), [data.py](HAT-P-7c_joint_NRM/data.py) |
| [hat-p-7-cascade](hat-p-7-cascade/) | [README.md](hat-p-7-cascade/README.md), [README.txt](hat-p-7-cascade/batch/README.txt), [README.txt](hat-p-7-cascade/cascade/README.txt), [README_JOINT.txt](hat-p-7-cascade/joint/README_JOINT.txt), [run.py](hat-p-7-cascade/cascade/run.py) |

For the legacy packages, the top-level `requirements.txt` comes from static imports. Use each package's environment notes. For the current manuscript and dynamics, follow [paper/README.md](paper/README.md) and [direct/REPRODUCE.md](direct/REPRODUCE.md).
