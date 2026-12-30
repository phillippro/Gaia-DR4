# 恒星自转与行星轨道几何

**《天文学杂志》（AJ）投稿准备稿 · 2026 年 12 月 30 日**  
[阅读论文（PDF，16 页）](outer-companions/paper/Gaia_DR4_Obliquity.pdf) · [带行号版本](outer-companions/paper/Gaia_DR4_Obliquity_review.pdf) · [数据表与复现代码](outer-companions/paper/) · [下载 LaTeX 压缩包](outer-companions/paper/Gaia_DR4_LaTeX.zip?raw=true)

[总目录](../README.md) · [研究概览](outer-companions/) · [303 颗主星的交叉匹配表](outer-companions/mutual_inclinations/results/host_crossmatch.csv) · [复现说明](outer-companions/REPRODUCE.md)

## 外行星摄动能否解释恒星自转轴与内行星轨道的错位？

2026 年 12 月 28 日的探索性研究从 303 颗主星出发，分别检验了三个问题。

- **错位较大的系统是否更常出现长周期天体测量信号？** [Gaia DR4 历元分析](outer-companions/epoch_study/)在 262 颗符合筛选条件的主星中发现，投影自旋轨道夹角绝对值大于 30° 的一组有 5/74 颗出现非周年信号，其余一组为 11/188，Fisher 双侧检验 p = 0.778。外轨道拟合未使用径向速度。这些信号还需确认其来源。
- **内外行星互倾角是否随恒星倾角增大？** [几何检验](outer-companions/mutual_inclinations/)采用已发表的天体测量与径向速度联合解。在外伴天体质量中位数低于 13 倍木星质量的 9 个系统中，投影自旋轨道夹角绝对值与互倾角下限的 Spearman ρ = +0.017，双侧置换检验 p = 0.982。内轨道升交点通常未知，真实互倾角仍有较大不确定性。
- **若每个系统都保留一颗能引起摄动的行星，Gaia 应能发现多少个信号？** [动力学与注入模拟](outer-companions/mutual_inclinations/dynamics/)选出 13 个内行星质量较小的系统，实际有 1 个信号。在指定的周期和动力学假设下，外行星质量按对数均匀分布时，1–10 倍木星质量的情景预期有 9.31 个信号，0.1–0.55 倍木星质量的情景预期有 0.51 个。该比较只适用于这一子样本和指定模型。

按[独立环境说明](outer-companions/REPRODUCE.md)安装依赖后，在本目录执行 `sh outer-companions/check.sh` 即可离线核验。请将 Gaia 源编号按字符串读取。

## 原有教学实验

[教学报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

投影角较小是否足以说明三维对齐？

每行抽取 4096 组高斯投影角和自转倾角，丢弃超界值。等概率保留自转轴镜像。通过球面余弦公式计算真实自旋轨道夹角，另对未知升交点差均匀采样。


### 教学实验的真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**可显式运行情景分析，正式模型需补充数据。** NASA PS 中有天球投影角的默认记录及可关联的 Gaia DR4 源。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

angles.csv 保存 id、投影角、两侧误差绝对值均值与轨道倾角。本次 76 条有效记录。情景模式采用自转倾角 90±10 度、外轨道倾角 90 度、选择概率 1。

这些倾角假设不能用于推断真实互倾角分布。结合测得的自转周期、半径及投影自转速度推断自转轴，另用外轨道独立后验校验。

**补充输入**　spin_template.csv 以 angles.csv 的 id 连接 spin、errSpin、outer（度）和 selection（0 至 1，不能为 0）。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

匹配投影自旋轨道角、恒星倾角估计和内外轨道倾角。统一为相对于视线的倾角。把选择模型给出的测量概率单独保存。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
id,lam,errLam,spin,errSpin,orbit,outer,selection
0,8.532078233124079,6.0,60.63479845838079,5.0,88.0,90.1334135164216,0.6752476251633461
~~~

id 本地整数；lam、errLam、spin、errSpin、orbit、outer 依次为投影角及误差、自转倾角及误差、内外轨道倾角，均为度；selection 为非零入样概率。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `id, lo, median, hi, psi_gt30, mutual_gt30, weight`。

lo、median、hi 为夹角的 16%、50%、84% 分位数。psi_gt30 与 mutual_gt30 为两种角度超过 30 度的比例。weight 为选择概率倒数。

模拟基准（种子 42，100 行输入）对应报告第二页的“按三维夹角中位数排序的模拟系统”。median    min = 7.868    /    median = 29.59    /    max = 61.7。以下检查中的 d 是结果表。

~~~python
assert (d.lo<=d['median']).all() and (d['median']<=d.hi).all()
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 分别固定两个镜像分支，比较均匀节点和共面节点先验。汇总时用选择权重，同时展示未加权结果和有效样本量。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

未知节点下的互倾角分布强烈依赖先验。真实分析应读入联合后验，保留自转周期、半径及投影速度的相关性。

[原研究提纲（英文）](outline.md)
