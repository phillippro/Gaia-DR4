# X 射线双星的动力学质量

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

吸积盘亮度如何改变光心轨道给出的质量约束？

由供体质量函数逐行求正根。开普勒第三定律给相对半长轴，乘以视差及质量份额与光份额之差的绝对值。按观测光心半长轴的高斯似然重加权。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**自动输出诊断表，完整模型需补充数据。** [Avakyan 等 LMXB 目录](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/675/A199/lmxbcat)、[BlackCAT V404 Cyg](https://www.astro.puc.cl/BlackCAT/info.php?id=15) 及 Gaia DR4 视场。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

lmxb.csv 含 349 行。按 GS 2023+338 的坐标计算角距，要求半角秒内唯一源。dynamics.csv 解析供体速度半幅、倾角和周期，conditional_mass.csv 在圆轨道及目录供体质量下求质量函数和条件质量。

光学场有近邻，先核对混光。条件质量未传播误差，不能把文献质量和同一批 RV 当独立约束。Gaia 视差不能替代光心半长轴。

**补充输入**　spectroscopy_template.csv 用 V404 的 K、ecc、incl、disc、alpha、err，每行一组参数，后两项是独立测得的光心半长轴及误差（mas）。未提供则仅给光谱条件解。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://heasarc.gsfc.nasa.gov/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

每次只输入一个系统的等权先验或光谱后验样本。K 必须来自供体吸收线。把光度分解换算到天测波段。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
P,K,ecc,donor,incl,disc,plx,alpha,err
3.0,150.9141512392633,0.05,0.8600651567511866,86.7542411817415,0.1953604649240894,2.0,0.06,0.02
~~~

P 天；K 为 km/s；ecc 偏心率；donor 太阳质量；incl 度；disc 为致密星一侧光通量份额；plx、alpha、err 为视差、去投影光心半长轴及误差，均为 mas。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `incl, disc, mass, alpha, weight`。

mass 单位太阳质量，alpha 为预测值，weight 总和为一。对 mass 排序后累加权重，读取中位数和可信区间。

模拟基准（种子 42，6000 行输入）对应报告第二页的“每 0.3 太阳质量区间的权重和（仅显示 0 至 15）”。mass = 2.25    /    prob = 0.24612。以下检查中的 d 是结果表。

~~~python
assert np.isclose(d.weight.sum(),1) and (d.mass>0).all()
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 分别采用暗盘和亮盘先验，检查权重是否仅集中在少量样本。按明暗态分开重算，比较光心符号翻转附近的解。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

假设盘与致密星同心且亮度固定，未含供体受照或喷流。不要重复使用已进入输入后验的天测似然，也不能凭单一质量阈值判定黑洞。

[原研究提纲（英文）](outline.md)
