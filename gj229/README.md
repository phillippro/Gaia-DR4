# GJ 229 的内双星光心校正

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

忽略 Ba–Bb 的光心运动，会怎样影响宽轨道曲率？

光心相对质心的位移为内轨道向量乘以次星光通量份额与质量份额之差 k。在 −0.8 到 0.8 扫描 k，每点重拟合位置、斜率和二阶项。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**自动输出诊断表，完整模型需补充数据。** Gaia DR4 主星 2940856402123426176，DR3 邻域、Hipparcos-2 HIP 29295，以及 [Brandt 等预印本表 1](https://arxiv.org/abs/1910.01652)。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

hst.csv 为自动抽取的 6 个 HST WFPC2 历元，东向为分离乘位置角正弦，北向为分离乘余弦。hst_curve.csv 给出两轴二次趋势残差。al_periods.csv 是主星 10 至 15 天诊断，不是 B 内轨道测量。本次主星有 213 个有效过境，DR4 主表视差缺失。

预印本与最终刊表可能有修订，尤其要核对首历元和导星系统误差。A 的 AL 不能顶替 B 的光心。内轨道模板必须有相位、投影方向和波段信息。

**补充输入**　relative_template.csv 按 HST 的 year、east、errE 对应 year、offset、err。另填同一时刻 Bb 相对 Ba 的有符号东向分离 inner（mas）；北向另跑。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://exoplanetarchive.ipac.caltech.edu/overview/GJ-229) · [Gaia Archive](https://gea.esac.esa.int/archive/)

由外部相对轨道投影得到 Bb 相对 Ba 的同轴分离。将 A 与未分辨 B 的相对位置统一为 B 减 A，扣除已知仪器偏差。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
year,offset,err,inner
0.0,30.060943415950888,0.2,0.0
~~~

year 十进制年；offset、err、inner 为 mas。inner 必须有正负号，不能填分离模长。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `light_minus_mass, acceleration, chi2, weight`。

light_minus_mass 是 k，acceleration 单位 mas/yr²。chi2 为残差平方和，weight 是平坦网格下归一化相对似然。比较 k=0 与最小值行。

模拟基准（种子 42，70 行输入）对应报告第二页的“光心系数与残差平方和”。light_minus_mass = -0.25    /    chi2 = 41.46。以下检查中的 d 是结果表。

~~~python
assert abs(d.loc[d.chi2.idxmin(),'light_minus_mass']+.25)<.04
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 对不同波段分别估计 k，按独立内轨道样本重复运行。若所有数据集中在同一内轨道相位，先补相位覆盖。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

二阶项只能表示局部曲率。模板为零或近似抛物线时 k 与外轨道退化，需要外部光度比和完整层级轨道。

[原研究提纲（英文）](outline.md)
