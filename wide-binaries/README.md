# 宽距双星的投影速度

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

远距样本的高速尾部是否对污染筛选敏感？

扣除透视项，以 29.785 乘总质量与间距之比的平方根归一化速度。按 1000、5000、10000 au 分箱，对中位数做 500 次双星级自助抽样。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可显式运行情景分析，正式模型需补充数据。** [El-Badry 等双星目录](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/MNRAS/506/2269/catalog)，默认前 50 对；前 3 对另取 Gaia DR4 视场。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

kinematics.csv 以 EDR3 自行差及平均视差换算 km/s。dr4_candidates.csv 将 EDR3 坐标按自行传播到候选历元，保留一角秒内的所有关联。R 大于 0.01 标为污染风险。

默认分析未将 EDR3 速度替换成 DR4。人工确认成对的唯一身份、视差和速度，再做独立重算。情景模式假定总质量 1.4 太阳质量、透视项均为零，不能据此检验 MOND。

**补充输入**　corrections_template.csv 用 kinematics.csv 的 row（从零起）关联，给出 msun、perspE、perspN，速度方向为第二颗减第一颗。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://doi.org/10.3847/1538-4357/ae0190) · [Gaia Archive](https://gea.esac.esa.int/archive/)

先把两星速度转到同一切平面。用系统空间速度预测不同视线的投影差。由相邻天空区域或错位目录估计偶然配对。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
au,msun,east,north,perspE,perspN,flag
10286.928618288228,1.4,0.36046560592117,-0.1996576207088485,0.01,0.02,0
~~~

au 投影间距；msun 总质量；east、north 及透视修正 perspE、perspN 均为 km/s；flag 为 0 表示通过污染筛查。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `clean, lower_au, n, median, p16, p84, fast_fraction`。

clean=0 为全样本，1 为通过筛查者。lower_au 为箱下界，n 为对数，p16 和 p84 为中位数重采样区间，fast_fraction 为超过根号二的比例。

模拟基准（种子 42，400 行输入）对应报告第二页的“去掉标记源后各间距箱的中位速度比”。median    min = 0.5465    /    median = 0.6879    /    max = 0.7331。以下检查中的 d 是结果表。

~~~python
assert d[d.clean==0].n.sum()==400
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 把近距箱作为对照。匹配距离、质量和自行误差后重算。向对照中注入未分辨伴星和假配对，比较尾部变化。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

归一化速度异常不等于引力定律偏离。质量低估、速度误差及潮汐扰动也会产生高速尾部。需对各引力模型施加同一选择函数后比较。

[原研究提纲（英文）](outline.md)
