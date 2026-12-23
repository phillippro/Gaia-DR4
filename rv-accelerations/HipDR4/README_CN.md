# Hipparcos IAD、Gaia DR4 逐过境天测及视向速度联合轨道

数据快照为 2026-12-23。母样本有 10,307 个互异的 Gaia DR4 和 HIP 编号。结果均按星计。此前全天交叉匹配的报告见附录。GitHub 版从已筛选的 parent.csv 和归算观测开始，保留联合拟合用到的列。以下命令均在 HipDR4 目录运行。

[项目入口](README.md) · [中文报告](Gaia_DR4_Acceleration_CN.pdf) · [最终采用的 303 个候选](results/union.csv) · [五个优先观测目标](results/priority_rv.csv)

直接运行 `python3 start.py` 可核对文件摘要、观测计数和各子样本。303 个源中有 263 个未在 NSS 标准轨道表和 OpenOrbit 中查到轨道。4 个亚恒星质量解均有既往记录。主样本中有 24 个源具备可比较的外部周期，其中 18 个相差至少 10%。近等质量双星、混光和多伴星解释仍需逐源复核。

## HIP 62350 的独立天测检验与 RV 计划

[拟合与复算](five/hip62350/) · [冷湖 12 夜表](five/hip62350/tables/hybrid_dates.csv) · [模拟判别率](five/hip62350/tables/validation.csv)

第 1–7 页是剔除 2004 年 ELODIE 后的检验。仅用天测得到周期 7.58 [6.83, 9.51] 年，若为单暗伴星则为 7.96 [7.10, 9.00] 倍木星质量。尚无法唯一确定伴星性质。2027–2028 年建议先测 12 夜的速度变化，同时检查双线和活动。测试过的采样均未达三模型可靠判别标准。

## 五个优先观测目标的后续分析

[最新方法与后验样本](five/) · [模型证据](five/tables/models.csv) · [历史 RV](five/rvsearch/) · [成像复核](five/imaging/)

中文报告第 8–16 页给出五颗星的联合拟合，后十四页保留此前样本筛选和全天匹配。HIP 62350 是冷巨行星候选，HIP 46754 有两个褐矮星质量分支。HIP 70253 有一处尚待复拍的近邻。五颗均未确认为新发现。上级报告脚本只重建历史部分，完整报告用 five/hip62350/report.py 生成。

## 先读结果

以下列出复算后各文件的含义。GitHub 版提供逐源简表、筛选表及优先名单。完整中间表和轨道扫描结果会在重新拟合后写入 `work/`。

- results/cuts.csv 逐级给出源数。strict.csv 是 5–50 年完整轨道候选。strict_curved 为真表示 RV 对直线趋势的额外改善也达到门槛。accepted.csv 比 strict.csv 宽一层。double_miss.csv 是该较宽层与两表均未收录的交集。
- results/Hipparcos_DR4_10307.csv 是简表。Gaia_DR4_ID 带文本前缀，可在电子表格中辨认。连接表格时请使用 64 位整数或把 source_id 指定为文本，避免丢失末几位。不要将试解参数直接当作测量结果。
- results/joint.parquet 是自由 K 最终逐源表，保留最佳候选和状态。results/constrained.parquet 是暗伴星假设下的加密搜索，只覆盖主星质量筛选合格者和额外复核对象。原始全表最佳试解在 fits/，不同阶段的 nseed 没有相加。加密搜索可能改写首选解。
- results/watch.csv 为重点天测待测目标，按经验评分排序，未达到严格轨道标准。followup.csv 包括已有文献线索、重采样不稳定及模型分歧的较宽名单。conditional_sub.csv 更宽，包含许多不可靠的形式解。模型预期 K 不能替代 RV 对 K 的测量。conditional_delta_rv_ms.csv 只输出所选暗伴星模式下相对 2027.0 的速度变化，单位 m/s，不能据此排除另一节点或其他周期。
- results/profiles.parquet 给出每个试探周期的最佳模式和统计量，free 对应自由 K，dark 对应暗伴星模型。results/wild.csv 是分组残差重采样。results/catalog_comparison.csv 是以 NSS 全协方差三阶压缩替代逐过境天测的对照。对照未参与主样本计数。fits/cat.parquet 中三条 VIM 不满足三阶基底，标为 VIM，不影响实际逐过境拟合。
- knownbin/ 与 phot/ 为目录核验及主星参数。hip/ 和 vel/ 包含实际观测及质控。al/ 是直接参与拟合的 Gaia DR4 归算过境。控制星系数和 48 个天区的刀切误差见 frame.json。报表图表使用完整样本重新计算。详细来源请见各子目录说明。

## 快速读取

```python
import pandas as pd
x = pd.read_csv('results/Hipparcos_DR4_10307.csv', dtype={'source_id':'string'})
s = x[x.strict]
print(len(s), s.no_kepler.sum(), s.strict_curved.sum())
print(s[s.no_kepler & s.unlisted].sort_values('gap_profile', ascending=False).head())
w = pd.read_csv('results/watch.csv', dtype={'source_id': 'int64'})
print(w[['hip','P','alt_profile','Mdark','Mlow','Mhigh','free_K','free_eK']])
```

## 离线复现

使用 Linux、Python 3.12 和支持 C++17 的 g++。安装 Noto Sans CJK 字体并满足 WeasyPrint 的 Pango 依赖。建议在新的虚拟环境运行。Windows 可用 WSL。若 CPU 不支持构建机指令，必须本机重新编译。本包没有预编译共享库。

```sh
python -m pip install -r requirements.txt
bash build.sh
python make_dark.py
bash build_dark.sh
python test_orbit.py
python start.py --fit
```

以上命令对 HIP 66586 和 HIP 62350 复拟合。全样本运行 `bash run_all.sh`，脚本会新建 `work/`，保留已发布的表格和 PDF。另一次运行可用 `bash run_all.sh work-second`。脚本不会覆盖已有工作目录。报告文字包含本次数据快照的解释，改动拟合方法后请复核文字与数字。

模型的不同起点在退化解附近可能因编译器和浮点差异而收敛到不同极值。test_orbit.py 用独立的 Kepler 求解器核对三种计算路径的导数与无噪声回收，不能代替实际观测的完整性检验。

要复算单个源，先运行 build.sh、make_dark.py 与 build_dark.sh。例如

```python
import joint as j
j.load()
i = next(i for i, h in j.refs.items() if int(h['hip']) == 62350)
obs = j.read_al()[i]
a = j.solve(i, obs, dense=True, limits=True)
print(a)
print(j.solve(i, obs, dense=True, limits=True, dark=True))
```

可选的原始资料重建须在单独目录进行。分片观测表只保留联合拟合用到的字段。原始下载缓存及早期全天交叉表需另备。独立查询用 select_parent.py 读取前次单独提供的 prev/DR4_Acceleration_Xmatch.parquet。复核源号后再运行 getacc.py。参考架可用 calget.py 和 frames.py 重算。原始历元天测很大，不重复打包，现有 al/ 已足够。重新下载时请使用新的工作目录，复制 parent.csv、phot/stars.csv 等输入。执行 download_al.py 可按顺序向 Gaia@AIP Data Delivery 申请 10,300 颗星，保留本地任务标识以便续取。大文件下载受队列时延和网络上限影响。使用 seven.py 从 Flatiron Bhumi 逐一取最后 7 个源作为补漏。再运行 reduce_al.py 和 verify_al.py。镜像单星接口仅用于少量核查，批量数据请使用数据中心的大宗服务。完整交付包不含临时服务令牌。其他观测和外部星表复现见各子目录 README。请遵守 Gaia/DPAC、Hipparcos、AIP、Flatiron、SDSS、LAMOST、VizieR、USNO 等数据使用和署名要求。

## 变量和筛选

- 时间相对 J2017.5。Hipparcos 原生 t 相对 J1991.25。P、Palt、alt_profile、eP、span 为儒略年。Tperi 为 J2017.5 之前最近一次名义近心点的儒略年。inc、node、omega、M0 为度，node 从北向东，正 RV 表示退行，omega 为主星的近心点幅角，K 取正。天测位置、光心半长轴 a0 和 plx 为 mas，自行为 mas/yr。K、eK、Kdark、gamma 和 sigma_rv 为 km/s。gamma 是透视修正输入，不是校准后的质心 RV。每个设备实际有独立的偏移参数。
- nh、ng、nr 是参与数值试拟合的扫描、过境、RV 历元数。nr 在严格层没有数据的 15 个源回退到名义值，rv_ok 为假，不能计入轨道数。简表的 robust_n 才是严格层 RV 计数。nd 是速度历元数减设备零点数。ngaia 和 n_gaia 等旧字段请按前次表头解释。twin_scope 为假时，twin_possible 为假不意味着近等质量双星已排除。
- M1 为太阳质量。Mdark 来自 (a0/plx)^3 / P^2 的暗伴星质量函数，Mrv 来自自由拟合 K 与倾角，单位木星质量。Mlow、Mhigh 同时改变主星质量及对数质量函数的局部误差。M20min、M20max 只改变主星质量 ±20%。都没有对备选模态边际化。暗伴星分支用 NSS 视差近似固定振幅比例，仍从过境估计视差，要求两者相差小于 10%。不使用星表解当第二套独立天测。自由 K 模型不强制振幅比例。
- P、e、相位先用投影后的线性轨道系数搜索。初始网格为 2.7–82 年的混合采样，局部优化允许 1.8–100 年、e ≤0.972。雅可比投影消去线性项，按通道残差上调形式误差。chiG、chiH、chiR 是各通道的残差平方和分别除以 max(1,ng−10)、max(1,nh−4)、max(1,nd−3)，只作经验质量诊断。dast、drv、drvt 是对无天测轨道、恒速、线性 RV 趋势的缩放改善。eP、ee、einc、eK 等为单一模态的形式误差，近圆轨道另用 elong。
- coverage 要求严格 IAD、严格速度、nh 和 ng 各至少 20、nd 至少 8、RV 跨度至少 3 年。ast_shape 要求 5–50 年、e <0.95、视差为正、eP/P <0.15、ea0/a0 <0.30、ee <0.20、einc <20°、enode <30°、elong <40°，并要求 eomega <45° 或 e+ee <0.25。dast 至少 100，两套天测的残差统计均小于 3。one_mode 还要求 gap 至少 9，joint 再要求 drv 至少 25、K/eK 至少 3、K 小于 150、chiR 小于 4。一个源只有先通过较宽的初筛才进入加密优化。精确触发条件在 assess.loose 和 assess.more 中。
- stable 要求去掉参考架校正、换全天校正、关闭透视、增大 Hipparcos 噪声、去掉 Gaia 首尾各约 12% 或 RV 首尾各约 15% 共八次局部扰动下，周期变化小于 15%、倾角变化小于 15°、偏心率变化小于 0.20、振幅变化小于 50%。preprofile 剔除混光、光谱、光度、近等质量、VIM 和短周期 RV 警告，且视差相容。gap、gap_profile 比较周期相差因子至少 1.2 的模态。后者额外以 80 个对数周期及附加周期逐点作轮廓优化并重新放开周期。selected 要求两种差值均至少 9 且优化未改善超过 4。短周期警告和观测空隙无法排除所有别名。
- strict 还要求同日按组翻转残差的 40 次重拟合中 bP20 不低于 0.90，K 与依据光心估计的振幅差绝对值小于三倍合成误差，并剔除 SB9 有第二分量振幅的源。strict_curved 额外要求 drvt 至少 9。这些是候选筛选条件。nohip_same 是去掉早期天测后仍满足形状、分离与速度条件且周期偏差小于 20% 的条件对照。重采样始于本次搜索的主模态及最多三个竞争模态。bP20、bMass80 等仅是条件重采样频率。
- no_kepler 表示 NSS 二体或多轨道与 OpenOrbit 均未收录轨道，已排除两条仅脉动与趋势的条目。旧 no_orbit 更保守。no_prior_known 再排除 Gaia 特殊轨道表、ASOI、分辨双星及 NASA 主星列表。unlisted 还排除 SB9、ORB6、疑似交叉和已知的 HD 205891、HD 4747。它不能证明文献首次发现。多个伴星可能对应不同目录分量。cat_period 是在 5–50 年范围最接近的目录周期，来自 phot/priors.csv。period10 是相差不到 10% 的诊断，非独立盲测。
- watch 只用于暗伴星分支。要求有效的主序质量与双星检验、无污染警告、扩展未命中、周期在区间内、质量点估计及局部上界低于 80、天测改善至少 75、eP/P <0.25、ea0/a0 <0.5、e <0.95、残差合格、通过八项扰动、加密后无大幅改善。与自由振幅解的周期差小于 20%、倾角差小于 25°、拟合代价恶化小于 9。compact 要求暗伴星 96 次重采样中 bP20 至少 70%、bMass80 至少 80%。这不会把名单升级为完整轨道。rank_metric 按竞争解差异、速度及天测改善、稳定性、双模型一致性和重采样表现排序，不作为显著性。

## 高精度 RV 补充复核

主统计共 294 颗。spectra/ 用历年公开的 HIRES 和 HARPS 差分速度另作独立扩展，具体取样见该目录说明。196 个符合附加数据覆盖要求的源中有 11 个通过进一步复核，2 个和主清单重叠。主表中的 strict 标志不会因这一步改变。results/union.csv 在 303 个不同源中优先采用通过复核的高精度解。简表中的 any_complete、adopt_extra、use_ 前缀分别给出去重结果、是否选用高精度解、最终选用的参数和误差。无前缀的 P、K 等保留原始自由振幅试解。extra_pass 为空表示未作高精度重拟合。

results/watch.csv 中有两颗需降级。HIP 30729 有显著的日尺度变化，HIP 79619 对高精度 RV 的振幅和周期不自洽。retain_watch 保留其余 11 颗。results/priority_rv.csv 是通过重采样且无上述警告的 5 颗优先跟进目标。简表可直接筛选 recommend。fast_flag 指同一仪器内间隔 0.01 至 10 天、标准误差小于 20 m/s 的成对速度，加入 5 m/s 误差底后最显著一对相差超过 6 倍合成误差且大于 20 m/s。该标记只用于复核名单的降级。高精度 RV 拟合缓存仅在再次运行时产生，重算时请在新目录运行并省略旧缓存 spectra/fit_high.parquet。
