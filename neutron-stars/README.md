# 脉冲星与 Gaia 的位置匹配

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

传播自行后，哪些光学对应体值得复核？

沿切平面线性传播差分位置，赤经方向需含 cos δ。计算终点距离及标准化距离。将中心沿 10 角秒环错开 12 次，记录每对落入三倍误差圆的比例。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可显式运行情景分析，正式模型需补充数据。** [ATNF PSRCAT](https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/) 中含 RAJ、DECJ、POSEPOCH、PMRA、PMDEC 的记录。对前 5 颗查询 Gaia DR4，各视场半径为 30 角秒加自行传播余量。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

pulsars.csv 列出可用脉冲星，candidates.csv 保留 pid 和完整 DR4 source_id。Gaia 坐标已在目标历元，代码只传播射电源。情景误差统一设为 0.3 角秒。

三倍误差只作筛查。需把射电位置、自行、视差、参考架和 Gaia 误差传播到共同历元。错位率不能当成后验匹配概率。

**补充输入**　errors_template.csv 按 pid 和 source_id 逐对填 err（角秒），长整数须以文本保存。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://www.atnf.csiro.au/research/pulsar/psrcat/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

从 ATNF 和 Gaia 构建候选对。每颗脉冲星的搜索区域应包含自行位移和 10 角秒错位环。先把视差和参考架差异统一。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
pid,dx,dy,pmx,pmy,dt,err
0.0,0.07,-0.02,2.0,-1.0,10.0,0.3
~~~

pid 为本地整数索引；dx、dy 为共同起点历元光学减射电位置差，单位角秒；pmx、pmy 为射电减光学自行，单位 mas/yr；dt 年；err 为终点单轴合成误差，单位角秒。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `pid, sep_arcsec, sigma, shift_rate`。

sep_arcsec 为角距，sigma 为角距除以单轴误差，shift_rate 是单个配对的错位命中率。保留同一 pid 的多个候选。

模拟基准（种子 42，200 行输入）对应报告第二页的“按标准化距离排序的前 20 对”。sigma    min = 0.17    /    median = 18.93    /    max = 26.93。以下检查中的 d 是结果表。

~~~python
assert d.shift_rate.between(0,1).all() and d.sigma.min()<3
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 按每个错位方向重新对整个星表匹配，按 pid 去重并分层统计背景率。对近邻候选复查颜色、视差、自行和双星时序解。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

单对错位率不能充当假关联概率。光学源可能是伴星。年轻脉冲星和星团区域需局部背景模型及二维误差椭圆。

[原研究提纲（英文）](outline.md)
