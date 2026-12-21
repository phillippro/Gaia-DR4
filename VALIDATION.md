# 真实接口复验记录

2026-12-21。按本次工作区的归档响应逐项执行，不随档案更新自动变化。每个项目使用真实 HTTP 数据，随后以相同 URL 从缓存校验 SHA-256 并重做预处理。下表列出处理行数，不能解释为探测数。对标有情景的项目，额外参数是明确给出的假设。未验证所有可选源、用户私有表和全部仪器路径。

## [luhman-16](luhman-16/)

~~~bash
python download.py --offline
~~~

gaia 2 · epoch_5353626573566855040 105 · epoch_5353626573563200384 105 · ccd_5353626573566855040 819 · transits_5353626573566855040 93 · ccd_5353626573563200384 782 · transits_5353626573563200384 88 · paired 83 · al_periods 151 · input 83

可直接运行 input.csv 先导拟合。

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

