# 宽距双星的投影速度

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

远距样本的高速尾部是否对污染筛选敏感？

扣除透视项，以 29.785 乘总质量与间距之比的平方根归一化速度。按 1000、5000、10000 au 分箱，对中位数做 500 次双星级自助抽样。

## 从零开始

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
