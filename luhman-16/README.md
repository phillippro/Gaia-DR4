# Luhman 16 AB 的差分天测

[总目录](../README.md) · [10–400 天双滤光片质量上限](two_filter/periods/README.md) · [214.48 天专项检验](two_filter/README.md) · [单滤光片对照](refit/README.md) · [实测分析](RESULTS.md) · [联合拟合](run_joint.py) · [模拟报告](report.pdf) · [模拟脚本](analysis.py) · [离线自检](test_demo.py)

## 10–400 天的双滤光片联合质量上限

**Gaia DR4 与 HST F814W、F606W 的联合盲搜未发现显著行星信号。** 在 1,008 个周期分别向 A、B 注入暗伴星信号，并在每次注入后重拟合双星轨道、视差、自行、各滤光片的参考系零点及噪声。两种滤光片共用 12 次 HST 访问，模型允许同次访问存在共同位移。

下表列出用 10–400 天双分量盲搜最大峰值反演的 **名义 95% 质量上限**，单位为木星质量。每个范围表示分组残差重采样和拟合混合噪声两种结果。主模型假设单颗暗伴星作圆周运动，轨道相位随机、取向各向同性。

| 注入周期（天） | A 的 95% 上限 | B 的 95% 上限 |
|---:|---:|---:|
| 10 | 0.827–0.997 | 0.669–0.833 |
| 40 | 0.319–0.363 | 0.277–0.325 |
| 45.91 | 0.432–0.550 | 0.396–0.490 |
| 100 | 0.165–0.199 | 0.142–0.173 |
| 214.48 | 0.107–0.127 | 0.093–0.112 |
| 365.25 | 0.070–0.078 | 0.061–0.072 |
| 400 | 0.064–0.075 | 0.055–0.068 |

对照此前单滤光片研究的 16 个周期、两个分量和两种噪声模型，共 64 组可比结果。双滤光片的全周期盲搜质量上限降低的中位数为 **30.9%**。达到 95% 正确恢复率所需质量降低的中位数为 **9.9%**。正确恢复还要求越过全局 1% 误报阈值，并找对宿主和频率。

**可靠性检验。** 主实验共注入 115,644,000 次。在 1,008 个周期和相邻频率之间的 1,007 个中点，用独立样本检验名义盲搜上限，模拟峰值超过观测参考值的平均比例分别为 94.89% 和 94.86%。挑选初检表现最弱的 40 组条件各重复 10,000 次后，名义盲搜上限的最低通过率为 91.50%，主模型保守质量的最低通过率为 97.07%。对模拟误差敏感的结论应优先参考保守质量。

**214.48 天、0.179275 木星质量的候选行星在两个分量周围均可排除。** 额外的全周期盲搜检验要求六种圆轨道模型和两种偏心率为 0.5 的注入模型在两种噪声分布下均通过。在该周期实际注入并通过全部 16 种组合的最低质量分别为 A 的 0.1651 和 B 的 0.1456 木星质量。若在该周期的详细网格中同时要求定周期检验和盲搜检验通过，八种模型中最保守的数值分别为 0.1734 和 0.1530。结论仅适用于所检验的模型与轨道分布，不能外推到任意取向或连续区间内的所有周期。

[联合分析与图表](two_filter/periods/README.md) · [逐周期上限](two_filter/periods/results/grid.tsv) · [全模型保守质量](two_filter/periods/results/envelope.tsv) · [各周期区间最弱约束](two_filter/periods/results/bands.tsv) · [20 个周期的模型对照](two_filter/periods/results/sensitivity.tsv) · [统计方法](two_filter/periods/METHODS.md) · [复验说明](two_filter/periods/REPRODUCE.md)

全模型盲搜另做了 45,238,000 次注入。对 0.179275 木星质量的伴星，A 在 194.42–400 天内的 51 个采样周期全部通过，B 在 130.12–400 天内的 83 个采样周期全部通过。B 在 128.42 天也通过，但 130.00 天仍无法确定。网格之间的周期不能直接据此判定。

在 `luhman-16/` 下运行以下命令可离线核对结果并生成交互图 `two_filter/periods/work/period-limits.html`。

~~~bash
python3 two_filter/periods/verify.py --checksums
python3 two_filter/periods/explore.py
~~~

## 214.48 天专项检验

以下专项实验在 214.48 天使用了更多注入样本，另含固定质量拟合和逐次剔除 HST 访问的检验。两组实验在该周期的 12 组蒙特卡洛区间均有重叠。

**2027-01-01**　在所检验的噪声和轨道假设下，Gaia DR4 与 HST F814W、F606W 联合天测可在 **95% 水平上排除 A 或 B 周围周期 214.48 天、质量 0.179275 木星质量的暗伴星**。两个分量均未发现显著行星信号。更低质量的行星仍可能存在。

两种滤光片共 36 次曝光，来自同样的 12 次 HST 访问。联合模型分别拟合东西、南北方向的零点和额外噪声，并允许同次访问存在共同误差。每次注入后都重新拟合双星轨道与噪声。下表以木星质量为单位，范围来自两种噪声模拟方式。主结果对随机相位、各向同性取向的圆轨道取平均。

| 分量 | 指定周期的 95% 上限 | 采用 10–400 天全局峰值的 95% 上限 | 95% 盲搜正确恢复所需质量 |
|---|---:|---:|---:|
| A | 0.076–0.078 | 0.108–0.123 | 0.225–0.262 |
| B | 0.068–0.070 | 0.094–0.111 | 0.204–0.233 |

按分量和噪声模型分组，主分析每组独立注入 20,000 次，指定周期的双分量最大统计量均高于实测值。允许参考系漂移、引入滤光片间相关误差、收紧 Gaia 选样，以及逐一剔除整次 HST 访问后，结论均保持不变。这些检验不能涵盖所有轨道构型或未知系统误差。

[双滤光片结果](two_filter/README.md) · [质量上限图](two_filter/results/mass_limits.png) · [稳健性检验](two_filter/results/robustness.tsv) · [固定质量检验](two_filter/results/direct.tsv) · [方法](two_filter/METHODS.md) · [复验步骤](two_filter/REPRODUCE.md)

## 早期 F814W 单滤光片分析与 16 个周期的质量上限

**2026-12-23**　每次注入后，分别在无行星模型和含行星模型中重拟合双星轨道、视差、自行、额外噪声和 Gaia 两分量的共同误差，同时更新离群点概率。信号加在各次 Gaia CCD 测量和 HST 曝光上，随后重新合并过境和访问。

下表给出 **214.48 天** 的结果。单位为木星质量，范围来自分组残差重采样与拟合混合噪声两种假设。条件上限表示 95% 的模拟会产生比实测更强的峰。盲搜恢复还要求超过全局 1% 误报阈值，并找对分量和周期。

| 分量 | 条件 95% 质量上限 | 95% 盲搜恢复所需质量 | 注入 0.1793 木星质量时的盲搜恢复率 |
|---|---:|---:|---:|
| A | 0.149–0.173 | 0.238–0.296 | 37.8%–73.0% |
| B | 0.131–0.152 | 0.218–0.257 | 58.2%–83.4% |

主拟合未发现显著的 214.48 天信号。质量上限对观测样本和仪器参考系有依赖。例如，允许 HST 参考系线性漂移后，A 的分组残差上限变为 0.183 木星质量。把两次 F814W 曝光换成每次访问的一次 F606W 曝光后，A、B 的上限分别变为 0.262–0.275 和 0.242–0.243 木星质量。主样本的结果对随机相位、各向同性倾角的圆轨道取平均，不能直接排除任意轨道构型。

共完成 2,364,000 次行星注入和 165,000 次无行星模拟。在 214.48 天、0.179275 木星质量的独立检验中，两分量及两种噪声模型下的 95% 上限覆盖真实注入质量的比例为 94.40%–95.45%。[覆盖率检验](refit/results/coverage.tsv) · [无行星时的预期上限](refit/results/expected_limits.tsv)

[结果与对照实验](refit/README.md) · [质量曲线](refit/results/mass_limits.png) · [16 个周期的质量表](refit/results/limits.tsv) · [完整方法](refit/METHODS.md) · [复验步骤](refit/REPRODUCE.md)

在 `luhman-16/` 下运行以下命令可离线核对表格，并生成可交互查看不同周期、分量和注入质量的 `refit/work/mass-limits.html`。

~~~bash
python3 refit/verify.py
python3 refit/explore.py
~~~

## Gaia DR4 与 HST 联合拟合先导实验

**固定权重先导结果**　联合拟合未发现有说服力的 214.48 天信号。10 至 400 天范围内最强峰在 28.30 天。按过境重采样的 10,000 次零信号实验中，10.4% 的最大峰达到或超过实测值。注入恢复率依赖噪声模型，暂不能排除 0.1793 木星质量的伴星。[完整结果、假设与文献](RESULTS.md) · [诊断图](results/diagnostics.png) · [结果表](RESULTS.md#published-tables) · [参数与数据来源](results/summary.json)

按 HST 的 B−A 方向，本文采用 A = `5353626573566855040`、B = `5353626573563200384`。这与 Gaia 近邻星论文图 7 的标签相反。仅用 Gaia 拟合后，36 个 HST 位置均支持上述对应关系。跨项目比较时请按 source_id 核对。

在本目录运行以下命令。首次执行会下载公开的 Gaia 数据和 Bedin 等 2017 年的 HST 论文。联合拟合使用表 7 的相对位置，主分析取 12 次 F814W 访问，另以 F606W 为对照。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
python run_joint.py --data observed --out joint_fit
python plot_joint.py
python -m unittest -v test_joint
python verify_results.py --run joint_fit
~~~

仅检查仓库内的参考表时，运行 `python verify_results.py` 即可，无需联网。

离线复验时先执行 `python download.py --offline --out observed`，再执行 `python run_joint.py --offline --out joint_fit` 和 `python plot_joint.py`。两个归档均已缓存后才可离线重放。单元测试在缺少观测文件时跳过归档复验。输出和字段说明见 [RESULTS.md](RESULTS.md#reproduction)。

## 旧版一维先导实验

以 A−B 消除共同平移。各仪器设独立零点，拟合线性漂移。用 95% 窄高斯和 5% 十倍宽高斯迭代加权，再固定权重逐周期加入正余弦项。

### 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可直接运行 input.csv 先导拟合。** Gaia DR4 两分量 5353626573566855040、5353626573563200384。按 source_id 获取星表和两套逐 CCD 天测。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

paired.csv 仅保留时间相差不超过 30 秒、扫描角差小于 0.05 度的唯一配对。本次得到 83 对。al_periods.csv 投影双轴轨道到逐次扫描方向，扫描 100 至 400 天。input.csv 则提供分别去趋势的差分先导实验，inst=0 仅代表 Gaia。

不能将单轴脚本的峰当作轨道确认。先查看两分量的 used 数量、混光与过境异常，复核 214 天附近的窗口函数。这里的 download.py 仅获取 Gaia 数据。上方联合程序从两分量的 CCD 表重新选样、转换切平面并加入 HST 观测。

~~~bash
python analysis.py --input observed/input.csv --out real_fit
~~~

用 --offline 从已下载的原始缓存回放整个流程；用 --stage prepare 只读取已整理的 CSV。两者都无需网络。更换样本或参数时请换输出目录，避免沿用旧表。下方原有示例和 PDF 讲解模拟实验。

## 离线模拟与安装

以下命令在本课题目录执行。推荐 Python 3.11。示例无需连接观测档案，安装依赖时需要软件源。

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test_demo.py
python analysis.py --demo --seed 42 --out demo
python analysis.py --input demo/synthetic.csv --out replay
~~~

自检在临时目录运行模拟与 CSV 回读，比较全部结果表，再检查本课题的数值条件。末行应为 PASS。Windows 可用 .venv\Scripts\activate 激活。相同输出目录会覆盖同名输出，请按实验分目录。

## 准备观测输入

[数据入口或方法文献](https://arxiv.org/abs/2403.08865) · [Gaia Archive](https://gea.esac.esa.int/archive/)

Gaia 和 HST 先扣除已知双星轨道、视差和自行，投影到相同方向并配对。每行一个共同历元，禁止直接相减不同扫描角的 AL 测量。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
day,A,B,errA,errB,inst
15.460766477111576,0.1505327484480504,0.0073688282670987,0.1,0.1,0
~~~

day 相对日；A、B 残差和 errA、errB 独立误差均为 mas；inst 为仪器整数编码。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `period, gain, amplitude`。

period 为天，gain 为加权残差平方和改善，amplitude 为 mas。weights.csv 记录正常点责任概率。recovery.csv 在去掉主峰后对每个周期和振幅注入 8 个相位，要求周期误差小于 5% 且改善超过 20。

模拟基准（种子 42，130 行输入）对应报告第二页的“差分残差的周期扫描”。period = 212    /    gain = 255.26。以下检查中的 d 是结果表。

~~~python
assert abs(d.loc[d.gain.idxmax(),'period']-214)<5
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 分别删除一个仪器及按过境分块打乱，比较全频带最大峰。将 214 天信号分别注入 A 或 B，检查是否因差分抵消。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

差分峰不能定位到单个分量。固定权重和同一噪声实现不能给出质量上限。本页开头的联合程序用共享质心轨道和 HST 二维相对位置检验该问题，并用质量和视差换算注入振幅。

[原研究提纲（英文）](outline.md)
