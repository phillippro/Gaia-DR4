# 真实接口复验记录

2026-12-21。按本次工作区的归档响应逐项执行，不随档案更新自动变化。每个项目使用真实 HTTP 数据，随后以相同 URL 从缓存校验 SHA-256 并重做预处理。下表列出处理行数，不能解释为探测数。对标有情景的项目，额外参数是明确给出的假设。未验证所有可选源、用户私有表和全部仪器路径。

## [luhman-16](luhman-16/)

~~~bash
python download.py --offline
~~~

gaia 2 · epoch_5353626573566855040 105 · epoch_5353626573563200384 105 · ccd_5353626573566855040 819 · transits_5353626573566855040 93 · ccd_5353626573563200384 782 · transits_5353626573563200384 88 · paired 83 · al_periods 151 · input 83

上述 83 对供 `input.csv` 一维先导拟合使用。

### 2026-12-23 联合拟合复验

在 `luhman-16/` 下用缓存的 Gaia 响应和 HST 论文执行以下离线复验。首次获取数据见[数据指南](DATA.md)。

~~~bash
python download.py --offline --out observed
python run_joint.py --offline --data observed --out joint_fit
python plot_joint.py
python test_demo.py
python -m unittest -v test_joint
python verify_results.py --run joint_fit
~~~

- 实测样本共含 1,360 次 AGIS 采用的 CCD 测量。A 有 80 次过境，B 有 75 次过境，两者同时观测 70 次。HST 表 7 的 36 行覆盖 12 次访问。分量归属依据 HST 的 B−A 方向核对，详见[源 ID 对照](luhman-16/RESULTS.md#which-source-is-a)。
- 原模拟自检和 8 项联合拟合测试通过。独立目录内从原始缓存重放，得到与参考版本一致的[参数摘要](luhman-16/results/summary.json)和[诊断图](luhman-16/results/diagnostics.png)。
- 条件模拟涵盖 Gaia 单独拟合与联合拟合、两种噪声模型，共 40,000 次无行星模拟和 36,000 次注入。已核对[周期扫描、恢复率和逐年剔除结果](luhman-16/RESULTS.md#published-tables)。模拟固定权重和双星轨道的局部导数，不能直接用作质量上限。

### 2026-12-23 逐次注入重拟合

在 `luhman-16/` 下运行 `python refit/verify.py` 即可核对已发布的数值表，无需下载原始数据。完整计算见[复现说明](luhman-16/refit/REPRODUCE.md)。

- 每个样本独立拟合无行星和含行星模型，更新双星轨道、额外噪声、Gaia 共同误差和离群点概率。主实验覆盖两个分量、两种噪声模型和 10 至 400 天内的 16 个周期。
- 共核对 2,364,000 次行星注入和 165,000 次无行星模拟，包括对照与独立检验。主实验的两种噪声模型各留出 5,000 次无行星模拟，分别有 44 和 42 次超过全局 1% 误报阈值。
- 使用本地原始数据时，`cd refit` 后执行 `make check`，15 项测试全部通过。独立求解的 20 次拟合中，两倍对数似然差的绝对值均小于 0.00000033。214.48 天、0.179275 木星质量的 4 组独立注入各 4,000 次，95% 上限的[实测覆盖率](luhman-16/refit/results/coverage.tsv)为 94.40%–95.45%。
- [两分量质量上限与恢复率](luhman-16/refit/README.md)对 HST 滤镜、参考系和轨道构型有依赖。表中的置信区间反映有限模拟次数带来的统计误差。

## [gj229](gj229/)

~~~bash
python download.py --offline
~~~

hst 6 · epoch_2940856402123426176 242 · field 12 · hip 1 · dr3 1 · ccd_2940856402123426176 1876 · transits_2940856402123426176 213 · al_periods 201 · hst_curve 6 · relative_template 0

自动输出诊断表，完整模型需补充数据。

## [epsilon-indi](epsilon-indi/)

~~~bash
python download.py --offline
~~~

gaia 2 · epoch_6412596012147286784 102 · epoch_6412596012148550528 106 · ccd_6412596012147286784 838 · transits_6412596012147286784 96 · ccd_6412596012148550528 726 · transits_6412596012148550528 82 · paired 82 · scan_profile 701 · fixed_axis_template 0

自动输出诊断表，完整模型需补充数据。

## [epsilon-eridani](epsilon-eridani/)

~~~bash
python download.py --offline
~~~

rv 1080 · elements 7 · gaia 1 · epoch_5164707970261890560 71 · ccd_5164707970261890560 607 · transits_5164707970261890560 69 · rv_all 1080 · rv_used 169 · ephemeris_used 1 · rv_all_profile 86 · input 169

可直接运行 input.csv 先导拟合。

## [wide-binaries](wide-binaries/)

~~~bash
python download.py --offline --scenario
~~~

pairs 50 · dr4_candidates 6 · kinematics 50 · scenario 50

可显式运行情景分析，正式模型需补充数据。

## [wd-accelerations](wd-accelerations/)

~~~bash
python download.py --offline
~~~

wd 24 · neighbors 200 · neighbors 234 · epoch_5617205933369326592 138 · wd_rank 24 · ccd_5617205933369326592 1158 · transits_5617205933369326592 131 · al_periods 161 · wide_template 0

自动输出诊断表，完整模型需补充数据。

## [neutron-stars](neutron-stars/)

~~~bash
python download.py --offline --scenario
~~~

pulsars 442 · candidates 11842 · scenario 11842

可显式运行情景分析，正式模型需补充数据。

## [gold](gold/)

~~~bash
python download.py --offline --scenario
~~~

planets 2239 · gaia 50 · linked 2239 · comparison 1398 · scenario 1398

可显式运行情景分析，正式模型需补充数据。

## [obliquity](obliquity/)

~~~bash
python download.py --offline --scenario
~~~

planets 82 · gaia 50 · linked 82 · angles 76 · scenario 76

可显式运行情景分析，正式模型需补充数据。

## [xray-binaries](xray-binaries/)

~~~bash
python download.py --offline
~~~

lmxb 349 · dynamics 1 · v404 3 · counterparts 3 · conditional_mass 1 · spectroscopy_template 0

自动输出诊断表，完整模型需补充数据。

## [kepler-long-transits](kepler-long-transits/)

~~~bash
python download.py --offline --scenario
~~~

koi 155 · timing 295187 · pairs 122 · scenario 122

可显式运行情景分析，正式模型需补充数据。

## [direct-imaging](direct-imaging/)

~~~bash
python download.py --offline --scenario
~~~

planets 233 · gaia 50 · linked 233 · orbits 233 · scenario 233

可显式运行情景分析，正式模型需补充数据。

