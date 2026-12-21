# GOLD 伴星分布与金属丰度

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

改变光谱筛选条件后，哪些质量比与周期区间的趋势仍存在？

在一太阳质量处分组，对周期和质量比取十进制对数后按整数分箱。用完备率倒数加权，计算加权计数、金属丰度均值和有效样本量。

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
