# ε Indi Ba 与 Bb 的质量比

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

哪一个质量比能让双星质心沿平滑轨迹运动？

设 q 为 Bb 与 Ba 质量比。对 (Ba+q Bb)/(1+q) 拟合二次曲线。方差由两独立误差按权重平方相加，再加一次公共误差方差。评分含对数方差项。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**自动输出诊断表，完整模型需补充数据。** Gaia DR4 的 6412596012147286784 和 6412596012148550528，分别取源表和 AF 序列。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

paired.csv 给出 82 组同向配对。scan_profile.csv 对每个质量比重拟合沿扫描投影的位置、自行、共同视差和两轴加速度。score 越小越好。

本次最小值落在 q=0.1 下边界，不能用作质量比测量。先检查两源不同切点、近邻串扰、门控、非线性轨道与共同误差。固定轴分析须用独立归算的位置。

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
