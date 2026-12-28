# GOLD 伴星分布与金属丰度

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

改变光谱筛选条件后，哪些质量比与周期区间的趋势仍存在？

在一太阳质量处分组，对周期和质量比取十进制对数后按整数分箱。用完备率倒数加权，计算加权计数、金属丰度均值和有效样本量。


## 外木星与内侧巨行星、超级地球的出现频率有关吗？

[联合分析与复现步骤](earth-jupiter/) · [英文报告](earth-jupiter/Gaia_DR4_Earth_Jupiter.pdf) · [四组对照实验](earth-jupiter/four/)

在 490 颗 CLS 恒星的真实观测时序上，将两种模拟假阳性率都固定为 1%。加入 Hipparcos 后，内外巨行星双周期恢复率由 0.254% 升至 2.743%，已有长期 RV 时由 18.622% 升至 19.484%。外木星与内巨行星呈正关联的迹象对先验敏感。短周期超级地球与外木星的联合恢复率仅 5.39%，现有数据仍允许压制和增强。报告还评估了 100 pc 内 FGK 主序星候选样本的统计功效。

[太阳系角动量与选择效应](angular-momentum/) · [英文报告](angular-momentum/Solar_angular_momentum.pdf)

## 巨行星的周期峰是否随恒星质量移动？

**2026 年 12 月 28 日联合分析** · [演化雪线检验](snowline/joint_20261228/) · [英文简报](snowline/joint_20261228/Snowline_joint_population.pdf) · [中文研究方案](snowline/joint_20261228/POSTDOC_CN.md) · [89 颗后续目标](snowline/joint_20261228/results/followup.csv)

剔除重复目标后，独立 Gaia 样本有 443 个候选轨道，径向速度样本有 117 颗宿主上的 132 个轨道。联合分析尚未确认雪线附近存在额外窄峰。若每个盘的雪线附近行星密度加倍，模拟检出功效在静态模型中为 86.5%，在两种演化模型中仅为 10.1% 和 11.8%。径向速度行星清单来自论文图表和档案数据的匹配，仍需核实逐星完备率。可用[公开积分数据和代码](snowline/joint_20261228/PROVENANCE.md)重新拟合总体模型。

**同日样本敏感性分析** · [窗口宽度与恒星质量](snowline/review_20261228/) · [中文研究简报](snowline/review_20261228/Snowline_review_CN.pdf) · [Zhang 等 70 星交叉表](snowline/review_20261228/zhang/) · [后续任务](snowline/review_20261228/NEXT_STEPS_CN.md)

在 505 颗 CLS 恒星的样本中，计数半宽从 0.100 改为 0.075 dex 时，校正后的中心超额由 +1.44 变为 −0.36，两组区间均跨零。另一套 342 星样本中，低质量端 92 颗搜索星只有一条轨道入选。当前数据仍难区分固定周期与随恒星质量线性移动的轨道峰。

[雪线研究主页](snowline/) · [选择效应报告](snowline/selection/output/pdf/Snowline_selection_EN.pdf) · [宽轨道联合拟合](snowline/outer_orbits/output/pdf/Outer_orbits_EN.pdf) · [博士后研究计划](snowline/postdoc/output/pdf/Snowline_research_plan.pdf) · [交接包](snowline/Snowline_postdoc_2026-12-24.zip)

在 339,385 颗近邻恒星中，448 个无警告的 OpenOrbit 候选体符合质量筛选条件。三个恒星质量组的周期峰均在约 1,400 天。落在参考雪线附近的有 204 个，在相似候选体之间随机交换周期后，期望值约为 207 个。长周期轨道的回收率有限，目前还不能确认雪线附近存在内禀的发生率峰值。

[径向速度与天体测量的可行性分析](snowline/rv_feasibility/)从加州遗产巡天的 546 颗目标星出发，其中 490 颗各有至少 13 次可用的 Gaia 观测。[联合分析](snowline/joint_20261228/)进一步比较了雪线内外的周期恢复率，并检验了第二套径向速度资料的作用。

### 最初的 GOLD 与 OpenOrbit v2.4 样本

[英文报告](snowline/Gaia_GOLD_OpenOrbit_Snowline_EN.pdf) · [分析代码与复现步骤](snowline/) · [含输入表的复现包](snowline/Snowline_OpenOrbit_repro.zip)

在 461 个无警告的 OpenOrbit 候选宿主中，线性雪线模型与固定周期模型分别将 256 和 258 个源划入中心区间。现有计数还无法区分这两种解释。报告比较了长周期轨道警告对偏心率分布的影响。此项分析与下方的金属丰度实验使用不同的输入表和脚本。

## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可显式运行情景分析，正式模型需补充数据。** NASA PS 公开比较样本，过滤为 Mass 和 [Fe/H]，利用明确的 Gaia DR4 ID 关联。支持用 --catalog 读取团队授权表。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

comparison.csv 含本次 1398 个公开比较对象。linked.csv 中 Gaia 列只覆盖请求的 ID。情景运行令 eff=selected=1，筛选前后应一致。正式 GOLD 数据需另用 python download.py --catalog my_gold.csv --out local_gold；字段 source_id,mass,period,q,feh,eff,selected。输出 local_gold/input.csv 与 gold_linked.csv。

公开样本与团队 GOLD 不等价。跳过最小质量标签并不能消除选择偏差。团队表默认只向 ESA 发送首批去重后的 DR4 ID，不发送其余参数。仅使用允许外部查询的 ID。

**补充输入**　selection_template.csv 用 row 匹配公开样本，填 eff、selected；团队表模式直接在表中提供。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

~~~bash
python download.py --stage prepare --extra calibration.csv --out observed
python analysis.py --input observed/input.csv --out real_fit
~~~

若暂时没有校准表，可以显式使用上文的假设做灵敏度练习。不要将情景输出当作完整观测约束。

~~~bash
python download.py --stage prepare --scenario --out observed
python analysis.py --input observed/scenario.csv --out conditional_fit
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

[数据入口或方法文献](https://gea.esac.esa.int/archive/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

按系统标识连接轨道、宿主星性质和注入恢复表。eff 取自相同宿主质量、周期和质量比区间的独立恢复实验。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
mass,period,q,feh,eff,selected
1.2739560485559631,3000.27299444108,0.1919609803654889,0.1303081241287918,0.8270505187356538,0
~~~

mass 宿主太阳质量；period 天；q 伴星与宿主质量比；feh 为 dex；eff 为零到一之间的非零完备率；selected 为光谱筛选通过标志。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `cut, solar_or_higher, logP, logq, n, weighted, neff, feh`。

cut=0 为全样本，1 为筛选后。solar_or_higher 为质量组，logP 和 logq 为箱下界。weighted 为加权计数，neff 为权重和平方除以权重平方和。

模拟基准（种子 42，800 行输入）对应报告第二页的“高质量组各非空箱的有效样本量”。neff    min = 26.87    /    median = 43.67    /    max = 61.71。以下检查中的 d 是结果表。

~~~python
assert (d.neff<=d.n+1e-8).all()
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 标出 neff 小于 5 的箱，不作趋势解释。改变质量分界、箱边和最低完备率，并对宿主星整组重采样。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

脚本读取外部效率，不自行估计搜寻完备率。发生率还需未检出宿主作为分母。要检验雪线随质量移动，应将周期转换成轨道尺度并传播宿主参数不确定度。

[原研究提纲（英文）](outline.md)
