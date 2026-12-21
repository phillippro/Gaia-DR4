# Luhman 16 AB 的差分天测

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

214 天周期能否同时通过离群点和跨仪器检验？

以 A−B 消除共同平移。各仪器设独立零点，拟合线性漂移。用 95% 窄高斯和 5% 十倍宽高斯迭代加权，再固定权重逐周期加入正余弦项。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可直接运行 input.csv 先导拟合。** Gaia DR4 两分量 5353626573566855040、5353626573563200384。按 source_id 获取星表和两套逐 CCD 天测。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

paired.csv 仅保留时间相差不超过 30 秒、扫描角差小于 0.05 度的唯一配对。本次得到 83 对。al_periods.csv 投影双轴轨道到逐次扫描方向，扫描 100 至 400 天。input.csv 则提供分别去趋势的差分先导实验，inst=0 仅代表 Gaia。

不能将单轴脚本的峰当作轨道确认。先查看两分量的 used 数量、混光与过境异常，复核 214 天附近的窗口函数。HST 精测位置未自动获取，联合时需另做参考架和扫描方向变换。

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

差分峰不能定位到单个分量。固定权重和同一噪声实现不能给出质量上限。下一步对原始二维位置与 AL 做共享质心轨道拟合，再用分量质量和距离换算注入振幅。

[原研究提纲（英文）](outline.md)
