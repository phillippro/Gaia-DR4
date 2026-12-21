# 白矮星加速度与长周期伴星

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

约束宽双星曲率后，白矮星分量是否仍需额外周期？

两分量各有位置与线性项，二阶项方向相反且按质量比约束。只给白矮星加一组正余弦，在 2 至 80 年对数网格上扫描。


## 真实观测数据

[下载脚本](download.py) · [共用程序及缓存说明](../DATA.md) · [实测接口复验](../VALIDATION.md)

**自动输出诊断表，完整模型需补充数据。** Gaia DR4 nss_acceleration_astro 与 gaia_source 联表，视差大于 10 mas，BP−RP 小于 1，绝对 G 大于 10+3(BP−RP)。

保留本目录的上一级 archive.py，先在本课题目录安装 requirements.txt。命令中的 observed 是本地数据目录。

~~~bash
python -m pip install -r requirements.txt
python download.py --out observed
~~~

wd_rank.csv 按显著性排序，输出加速度模长。首次取回 24 个颜色星等候选，默认只下载原始返回首行的天测与邻域。al_periods.csv 是单星投影周期扫描。可用 --pair WD_ID REF_ID --ratio 1.5 另行下载指定两源并生成 pair_al.csv 和 pair_scan.csv，质量比须替换为实际参考星质量除以白矮星质量。

颜色切割不能确认白矮星身份。配对模式要求至少 15 个共同过境，按反向加速度约束两星，须核对病态矩阵与长期退化。未自动拼入历史位置。

**补充输入**　wide_template.csv 供历史固定轴联合分析，需要 year、wd、ref、errW、errR、ratio；使用 --pair 时独立运行，无需该表。 将填好的表另存为 calibration.csv。模板在 observed 下，脚本每次运行可能重写空模板，请勿直接编辑原模板。补充表只用于本地拼接。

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

[数据入口或方法文献](https://gea.esac.esa.int/archive/) · [Gaia Archive](https://gea.esac.esa.int/archive/)

选择有历史位置的分辨宽双星。将同历元位置变换至公共轴，先校准参考架及视差。历史位置未配对时需扩展设计矩阵，不要插值伪造观测。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
year,wd,ref,errW,errR,ratio
-24.0,-59.65562263361965,30.217988619901867,0.08,0.08,2.0
~~~

year 十进制年；wd、ref 及 errW、errR 为 mas；ratio 为参考星质量除以白矮星质量。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `period_yr, gain, amp_mas`。

period_yr 为年，gain 为两模型加权残差平方和之差，amp_mas 为投影振幅。检查峰是否紧邻边界。

模拟基准（种子 42，56 行输入）对应报告第二页的“额外圆轨道的拟合改善”。period_yr = 8.4821    /    gain = 1858.8。以下检查中的 d 是结果表。

~~~python
assert abs(d.loc[d.gain.idxmax(),'period_yr']-8)<1
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 去掉历史历元、改变质量比，并把附加信号交换给参考星。比较短基线下的峰和振幅是否仍稳定。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

未覆盖完整周期时，圆轨道与低阶项会退化。历史点需独立零点标定。后续用物理宽轨道、非圆伴星和跨任务协方差替换近似模型。

[原研究提纲（英文）](outline.md)
