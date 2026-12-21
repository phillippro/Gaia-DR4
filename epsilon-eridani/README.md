# ε Eridani b 的偏心率

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

活动校正和仪器取舍会否改变偏心率偏好？

以牛顿法求偏近点角，在 e=0 至 0.85 上逐点拟合速度半振幅和仪器零点。分别加入或移除线性活动项，依次去掉每台仪器。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可直接运行 input.csv 先导拟合。** Gaia DR4 5164707970261890560、[California Legacy Survey 表 6](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/255/8/table6) 的 CPS 22049、NASA PS 的 eps Eri b 轨道文献行。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

rv_all.csv 保留有效误差的全部 RV，rv_all_profile.csv 对各仪器拟合独立零点。原始 1080 行中仅 169 行有正 SVal，input.csv 用这部分做活动对照。本次仅剩 j 一台仪器，不能做留一仪器验证。ephemeris_used.csv 保存近心时刻数值最大的完整星历。

该选法不代表最新或最优文献。若 signed_K 为负，核对恒星与行星近心点幅角是否相差 180 度。天测与 RV 分开整理，尚未联合采样。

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

[数据入口或方法文献](https://exoplanetarchive.ipac.caltech.edu/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

将各仪器 RV 转至统一符号和时间系。由同一外部星历给出平近点角和恒星近心点幅角。活动指标在各仪器内中心化。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
mean_rad,omega_rad,rv,err,activity,inst
0.1245421291881053,0.6,10.2921617791446,1.0,0.1195641810935872,0
~~~

mean_rad、omega_rad 弧度；rv、err 为 m/s；activity 为无量纲指标；inst 为非负仪器整数编码。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `omit, activity, e, K, chi2`。

omit 为 −1 时使用全部数据，其余为留出仪器。activity 为模型开关，K 为 m/s。每组独立找 chi2 最低点并检查负 K。

模拟基准（种子 42，180 行输入）对应报告第二页的“全部仪器并校正活动后的偏心率扫描”。e = 0.23    /    chi2 = 182.25。以下检查中的 d 是结果表。

~~~python
assert abs(d.iloc[:172].iloc[86:].sort_values('chi2').iloc[0].e-.24)<.08
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 在相同数据子集比较不同活动模型。用独立天测轨道检验最佳解的相位和方向。保持一致的恒星与行星幅角约定。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

这是固定周期、相位与幅角的剖面扫描。不能跨不同样本直接比较绝对 chi2。进一步联合采样星历、抖动和相关活动噪声后才能报告偏心率后验。

[原研究提纲（英文）](outline.md)
