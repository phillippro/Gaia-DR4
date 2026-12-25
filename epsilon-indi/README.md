# ε Indi Ba 与 Bb 的质量比

[总目录](../README.md) · [实测报告](RESULTS.md) · [联合拟合](run_indi.py) · [模拟报告](report.pdf) · [模拟自检](test_demo.py)

## 三源天测和成像联合检验（2026-12-25）

[最新结果与图表](../brown-dwarfs/epsilon-indi-checks/README.md) · [重建天测结果](../brown-dwarfs/companion-data/README.md) · [独立检验与模拟步骤](../brown-dwarfs/epsilon-indi-checks/REPRODUCE.md) · [其他褐矮星系统](../brown-dwarfs/moons/README.md)

联合使用 A、Ba、Bb 的 83、57、45 次 Gaia 过境，43 组二维相对位置和 15 组 FORS2 一维投影。没有发现可信的新卫星。**若周期固定为 100 天，假设单个暗伴星沿圆轨道运行，Ba、Bb 的 99% 质量上限分别为 1.46、1.63 个木星质量。** 成像资料只保留已发表的 32 个 NACO 历元时，结果为 1.48 和 1.68 个木星质量。成像误差加倍时为 2.07 和 2.87。NACO 误差的标定仍需复核。

下方保留最初的双星轨道和卫星搜寻。新版增加了主星 A 及成像历元，盲搜检验采用 10–180 天的周期范围。固定周期质量上限与盲搜回收率回答不同问题，比较两次搜寻时还需区分噪声假设和阈值。

## Ba 与 Bb 的卫星搜寻（2026-12-23）

**在 1–300 天内，没有发现达到全局 1% 误报阈值的圆轨道信号。** Gaia DR4 和 NACO 联合搜寻中，Ba 与 Bb 的最高峰分别位于 1.363 和 1.200 天。按两颗星及全部试探频率校正后，分组自举误报概率分别为 13.4% 和 98.4%。

采用实测残差重采样，100 天周期、1 木星质量的暗伴星在 Ba 和 Bb 上的正确回收率分别为 47% 和 43%。使用形式误差生成高斯噪声时降为 4% 和 6%。低质量卫星仍难以排除。文中回收率是给定模型的模拟结果，不能作为质量后验上限。

[搜寻报告](SATELLITES.md) · [周期图与回收率](satellite_results/satellites.png) · [分质量与周期的结果](satellite_results/recovery.csv) · [三体积分](satellite_results/dynamics.csv)

先按下节命令准备完整观测缓存，再运行以下命令。搜寻过程中只读本地数据，结果存入 satellite_results。

~~~bash
python3 run_satellite.py
python3 -m unittest -v test_satellite test_indi
~~~

## Gaia DR4 与 VLT/NACO 联合轨道（2026-12-23）

使用 57 次 Ba 和 45 次 Bb 的 Gaia 沿扫描天测，以及 [Chen 等（2022）表 3](https://arxiv.org/pdf/2205.08077#page=8) 的 32 个相对天测历元，得到 **q = M(Bb)/M(Ba) = 0.7908**。逐点重拟合其余参数后，Δχ² = 1 的区间为 **0.7840–0.7976**。仅用 Gaia 得到 0.7902。主模型假设每次共同过境有 0.5 mas 的公共误差，仍须独立核实系统误差。

首轮 82 对中，有 8 对把同一图像峰归给了两颗星，另有 29 对带多峰标志。主拟合使用 45 对独立窗口和 12 次仅有 Ba 的过境。逐年删除观测后，q 在 0.7886–0.7931 之间。任意二次加速度会吸收内轨道信号，故另用宽距主星可产生的引力加速度尺度检查结果。

[轨道与残差图](results/orbit.png) · [原始配对审计](results/pair_audit.csv) · [敏感性检验](results/sensitivity.csv) · [参数和数据来源](results/summary.json)

在本目录执行以下命令。首次运行需联网，原始缓存保存在 observed 下，派生结果写到 results 下。已有完整缓存时，两个下载与拟合命令都可加 `--offline`。联合拟合无需手工提供固定轴位置。

~~~bash
python3 -m pip install -r requirements.txt
python3 download.py --out observed
python3 run_indi.py --plot
python3 -m unittest -v test_indi
~~~

## 原始固定轴教学实验

哪一个质量比能让双星质心沿平滑轨迹运动？

设 q 为 Bb 与 Ba 质量比。对 (Ba+q Bb)/(1+q) 拟合二次曲线。方差由两独立误差按权重平方相加，再加一次公共误差方差。评分含对数方差项。


### 首轮观测诊断与固定轴输入

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**首轮脚本自动输出诊断表，联合轨道另用上方的实测流程。** Gaia DR4 的 6412596012147286784 和 6412596012148550528，分别取源表和 AF 序列。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

paired.csv 给出 82 组同向配对。scan_profile.csv 对每个质量比重拟合沿扫描投影的位置、自行、共同视差和两轴加速度。score 越小越好。

原始扫描最小值落在 q=0.1 下边界，不能用作质量比测量。[实测报告](RESULTS.md) 逐项检查了图像混叠、切点、加速度和共同误差。以下固定轴分析仍须用独立归算的位置。

**补充输入**　fixed_axis_template.csv 需要 year、Ba、Bb、errA、errB、common。使用同一固定天球方向的分辨双星位置与误差，不能逐行复制不同方向的 AL。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

~~~bash
python download.py --stage prepare --extra calibration.csv --out observed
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

[数据入口或方法文献](https://doi.org/10.3847/1538-4357/aadadc) · [Gaia Archive](https://gea.esac.esa.int/archive/)

交叉配对同历元的两个分量，统一投影轴和参考架。先减周年视差。由邻星残差估计每个历元的公共平移。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
year,Ba,Bb,errA,errB,common
-3.0,112.435232958141,-176.58575077052797,0.5,0.5,0.6
~~~

year 十进制年；Ba、Bb 位置，errA、errB 独立误差及 common 公共误差均为 mas。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `q, acceleration, deviance, weight`。

q 为网格，acceleration 为 mas/yr²，deviance 为条件评分，weight 为归一化相对权重。用最低评分处的 q 重建质心残差。

模拟基准（种子 42，80 行输入）对应报告第二页的“质量比的条件评分”。q = 0.666    /    deviance = -3.0991。以下检查中的 d 是结果表。

~~~python
assert abs(d.loc[d.deviance.idxmin(),'q']-2/3)<.01
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 将 common 设零后重跑，对比曲线宽度。分别使用两个坐标方向，并删除覆盖最密的一季检查稳定性。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

这里采用投影质心近似，未拟合两个位置的完整联合似然。若内轨道只覆盖短弧，公转也会进入二次项，应加入独立相对轨道及宽距主星加速度先验。

[原研究提纲（英文）](outline.md)
