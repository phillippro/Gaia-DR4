# 直接成像目标的观测排序

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

在哪些日期，伴星最可能同时满足角距和对比度要求？

二分求解开普勒方程，将轨道旋转并投影为角距。工作角范围内的极限星等差取 limit 加 slope 乘角距与内工作角之比的十进制对数。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可显式运行情景分析，正式模型需补充数据。** NASA PS 中轨道参数完整且视差为正的默认解，按显式 DR4 ID 下载对应源表。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

orbits.csv 把周期化为儒略年、近心时刻化为十进制年。情景运行使用 --year 2028、星等差 12、内外工作角 100 和 700 mas、内边界极限 10 等、斜率 5 等每十倍角距。

本次 233 个名义轨道，每目标单样本只给 0 或 1。不能将其解释成后验探测率。需要概率时，应按 README 直接提供多组联合轨道样本并采用仪器实测曲线。

**补充输入**　instrument_template.csv 以 target 关联，填 year、dm、iwa、owa、limit、slope。可为每个目标提供多个观测日期。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://exoplanetarchive.ipac.caltech.edu/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

将每个目标的等权轨道后验复制到各候选观测日期。使用同一波段的亮度差和仪器对比度曲线。每行对应一个轨道样本和一个日期。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
target,P,a,e,i,omega,tp,plx,dm,year,iwa,owa,limit,slope
1,7.869780242779816,3.432199941317494,0.3915249335573866,87.92937310639986,237.8741813011928,2024.4446365277752,60.0,13.637277346363756,2028.0,100.0,700.0,10.0,5.0
~~~

target 本地整数；P、tp、year 为周期、近心时刻和观测年，统一用年；a 为 au；e 偏心率；i、omega 为度；plx、iwa、owa 为 mas；dm、limit 为星等差；slope 为每十倍角距的星等增量。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `target, year, n, p16, median, p84, geometry, visible`。

每行汇总一个目标和日期。p16、median、p84 为角距分位数，单位 mas。geometry 为角距通过率，visible 为同时满足对比度的样本比例。

模拟基准（种子 42，4000 行输入）对应报告第二页的“不同目标的可见样本比例”。target = 2    /    visible = 0.507。以下检查中的 d 是结果表。

~~~python
assert (d.visible<=d.geometry).all() and len(d)==2
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 比较不同历元和不同内工作角，核查 visible 不超过 geometry。用实测曲线插值替换简化模型，并对亮度演化模型重复计算。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

径向对称假设下无需升交点。非对称遮挡、位置角覆盖与视场旋转需要二维灵敏度图。可见比例不包含天气、调度或完整的仪器恢复效率。

[原研究提纲（英文）](outline.md)
