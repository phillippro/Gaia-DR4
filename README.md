# Gaia DR4 研究项目 · Research projects

共 **46 个课题**，每个目录均提供代码和说明。点击目录名查看各课题的使用说明。代码包含先导分析、模拟和后随观测工具。各项目的观测数据、运行环境及验证程度不同，解读结果前请核对相应说明。

## 已有代码与报告

| 课题 | 研究问题与方法 | 报告 |
| --- | --- | --- |
| [小行星掩星 · Stellar occultations](stellar-occultations/) | 将小行星过境轨迹与背景恒星交叉匹配，按遮挡概率排序，再联合拟合逐 CCD 测光与沿扫描方向的天测。百万次过境测试使用合成数据，真实档案接口仍待验证。 | [中文先导报告](stellar-occultations/Gaia_DR4_Occultations_v3.pdf) |
| [巴纳德星 · Barnard’s Star](barnards-star/) | 结合 Gaia 天测、Hipparcos 和历史视向速度，研究恒星运动拟合对冷行星信号的影响。比较相关噪声模型，并用圆轨道注入恢复评估灵敏度。 | [中文研究指南](barnards-star/Barnard_Star_Gaia_DR4_CN.pdf) |
| [CD−35 2722 B](cd-35-2722/) | 检验 Gaia 能否独立确认褐矮星周围的 171 天视向速度信号。联合分析 23 次视向速度观测与 16 次 Gaia 过境，估计伴星质量及轨道倾角的条件限制。 | [研究报告](cd-35-2722/results/CD35_2722_DR4_Epoch_Report.pdf) · [限制图](cd-35-2722/results/limits.pdf) |
| [行星系统互倾角 · Mutual inclinations](mutual-inclinations/) | 使用 [49 个宿主星的清单](mutual-inclinations/hosts.csv) 设计统计检验，研究控制周期和观测到的行星数后，内侧凌星行星的质量是否与外侧巨行星的轨道对齐程度有关。 | [研究方案](mutual-inclinations/Gaia_DR4_Mutual_Inclinations.pdf) |


## 行星与多星系统

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [hat-p-7](hat-p-7/) | HAT-P-7 的伴星轨道与热木星迁移实验 | [报告](hat-p-7/hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf) |
| [hd20794](hd20794/) | HD 20794 的冷行星质量、倾角及外伴星约束 | 代码 |
| [hd41004](hd41004/) | HD 41004 的双星混光、图像拟合和行星信号恢复 | [报告](hd41004/HD41004-Gaia-DR4/HD41004_Gaia_DR4_Student.pdf) |
| [hd4113](hd4113/) | HD 4113 的轨道拟合与独立视向速度输入 | 代码 |
| [ltt1445](ltt1445/) | LTT 1445 三星系统的相对天测与轨道分析 | [报告](ltt1445/ltt1445-gaia-dr4/docs/Gaia_DR4_HST_JWST_LTT1445_CN.pdf) |
| [pi-men](pi-men/) | π Mensae 的视向速度与天测联合轨道拟合 | [报告](pi-men/pi-men-gaia-dr4/Pi_Men_Gaia_DR4_Student_Guide.pdf) · [报告2](pi-men/pi-men-gaia-dr4/reference/Pi_Men_Joint_Fit.pdf) |
| [proxima](proxima/) | 比邻星 c 的参考星校准及视向速度检验 | 代码 |
| [sirius](sirius/) | 天狼星 AB 的多任务天测轨道 | [报告](sirius/Sirius-AB/docs/Sirius_AB_HST_CN.pdf) |
| [tau-ceti](tau-ceti/) | τ Ceti 周围参考星的天测系统误差检验 | 代码 |
| [transit-followup](transit-followup/) | 利用轨道后验样本筛选凌星后随目标 | 代码 |
| [v3101-cyg](v3101-cyg/) | V3101 Cyg 双星轨道联合分析 | 代码 |
| [brown-dwarfs](brown-dwarfs/) | 已分辨褐矮星的伴星候选筛选与假阳性检查 | 代码 |

## 白矮星、黑洞与致密伴星

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [g3425](g3425/) | G3425 隐藏内双星的光谱搜索、轨道约束和注入恢复 | 代码 |
| [gaia-bh4](gaia-bh4/) | Gaia BH4 的 TESS 光变与天测轨道分析 | [报告](gaia-bh4/Gaia-BH4/docs/BH4_TESS_Gaia_CN.pdf) · [报告2](gaia-bh4/Gaia-BH4/docs/Gaia_BH_1PN_CN.pdf) · [报告3](gaia-bh4/Gaia-BH4/docs/Gaia_BH_Relativity_CN.pdf) |
| [black-hole-relativity](black-hole-relativity/) | 黑洞双星的相对论轨道效应及注入实验 | 代码 |
| [gd133](gd133/) | GD 133 的白矮星脉动计时与伴星灵敏度 | [报告](gd133/docs/GD133_Injection_CN.pdf) |
| [gd66](gd66/) | GD 66 的脉动时延与天测行星检验 | 代码 |
| [pulsators](pulsators/) | 适合脉动计时研究的恒星样本筛选 | 代码 |
| [wd-transits](wd-transits/) | 白矮星单次深凌星搜索与天语后随 | [报告](wd-transits/docs/Gaia_DR4_WD_Transits_Tianyu.pdf) |

## 跨巡天天测、成像与恒星近遇

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [ab-aur-pds70](ab-aur-pds70/) | AB Aur 与 PDS 70 的 Gaia 残差图像和行星位置检验 | 代码 |
| [euclid](euclid/) | Gaia 目标与 Euclid 历史成像交叉匹配 | 代码 |
| [euclid-1440788221583803008](euclid-1440788221583803008/) | Gaia 1440788221583803008 的 Euclid VIS 天测 | 代码 |
| [gj710](gj710/) | GJ 710 的视向速度和天测联合轨道拟合 | 代码 |
| [hst-csst](hst-csst/) | Gaia、HST 与 CSST 联合天测精度预估 | 代码 |
| [hst-jwst](hst-jwst/) | Gaia 目标与 HST、JWST 曝光覆盖交叉筛选 | 代码 |
| [microlensing](microlensing/) | 半人马座 α 星和比邻星的微引力透镜事件预报 | 代码 |
| [rv-accelerations](rv-accelerations/) | 天测加速度源与高精度视向速度巡天交叉匹配 | 代码 |
| [solar-encounters](solar-encounters/) | 太阳系近遇恒星的轨迹与不确定性 | 代码 |

## 恒星活动与光回声

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [au-mic](au-mic/) | AU Mic 的 TESS 耀斑光回声及多波段验证（配套研究） | [报告](au-mic/au-mic-flare-echoes/AU_Mic_TESS_Echo_CN.pdf) |
| [flares](flares/) | 耀斑期间的光心偏移与未分辨伴星检验 | 代码 |

## 学生研究实践 · 12 个可独立运行的课题

以下项目均提供两页中文研究报告、输入字段定义、模拟数据生成和数值自检。报告中的图表来自模拟，不能作为天体实测结论。现在可以直接获取真实观测。请先看 [下载与预处理指南](DATA.md) 及 [12 项复验记录](VALIDATION.md)。2 个课题直接生成先导拟合输入，6 个支持显式情景分析，4 个先输出观测诊断并提供补充表模板。

以 Luhman 16 为例，从仓库根目录执行以下命令。其他课题的数据准备要求请看对应目录。

~~~bash
cd luhman-16
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python download.py --out observed
python analysis.py --input observed/input.csv --out real_fit
python test_demo.py
python analysis.py --demo --out demo
python analysis.py --input demo/synthetic.csv --out replay
~~~

将最后一行的输入换为自己的观测表，并指定新的输出目录。

| 课题目录 | 研究内容 | 材料 |
|---|---|---|
| [luhman-16](luhman-16/) | Luhman 16 AB 双分量联合拟合和 214 天信号检验 | [下载](luhman-16/download.py) · [代码](luhman-16/analysis.py) · [报告](luhman-16/report.pdf) · [自检](luhman-16/test_demo.py) |
| [gj229](gj229/) | GJ 229 系统的天测约束 | [下载](gj229/download.py) · [代码](gj229/analysis.py) · [报告](gj229/report.pdf) · [自检](gj229/test_demo.py) |
| [epsilon-indi](epsilon-indi/) | ε Indi Ba 与 Bb 的分辨天测 | [下载](epsilon-indi/download.py) · [代码](epsilon-indi/analysis.py) · [报告](epsilon-indi/report.pdf) · [自检](epsilon-indi/test_demo.py) |
| [epsilon-eridani](epsilon-eridani/) | ε Eridani b 的轨道偏心率 | [下载](epsilon-eridani/download.py) · [代码](epsilon-eridani/analysis.py) · [报告](epsilon-eridani/report.pdf) · [自检](epsilon-eridani/test_demo.py) |
| [wide-binaries](wide-binaries/) | 宽距双星引力检验与未分辨伴星污染 | [下载](wide-binaries/download.py) · [代码](wide-binaries/analysis.py) · [报告](wide-binaries/report.pdf) · [自检](wide-binaries/test_demo.py) |
| [wd-accelerations](wd-accelerations/) | 从白矮星加速度解约束长周期轨道 | [下载](wd-accelerations/download.py) · [代码](wd-accelerations/analysis.py) · [报告](wd-accelerations/report.pdf) · [自检](wd-accelerations/test_demo.py) |
| [neutron-stars](neutron-stars/) | 中子星候选体的天测筛选 | [下载](neutron-stars/download.py) · [代码](neutron-stars/analysis.py) · [报告](neutron-stars/report.pdf) · [自检](neutron-stars/test_demo.py) |
| [gold](gold/) | GOLD 样本的质量比、轨道周期与金属丰度 | [下载](gold/download.py) · [代码](gold/analysis.py) · [报告](gold/report.pdf) · [自检](gold/test_demo.py) |
| [obliquity](obliquity/) | 恒星自转倾角与外伴星系统结构 | [下载](obliquity/download.py) · [代码](obliquity/analysis.py) · [报告](obliquity/report.pdf) · [自检](obliquity/test_demo.py) |
| [xray-binaries](xray-binaries/) | X 射线双星的动力学质量 | [下载](xray-binaries/download.py) · [代码](xray-binaries/analysis.py) · [报告](xray-binaries/report.pdf) · [自检](xray-binaries/test_demo.py) |
| [kepler-long-transits](kepler-long-transits/) | 利用 Gaia 振幅与 Kepler 双次凌星周期别名 | [下载](kepler-long-transits/download.py) · [代码](kepler-long-transits/analysis.py) · [报告](kepler-long-transits/report.pdf) · [自检](kepler-long-transits/test_demo.py) |
| [direct-imaging](direct-imaging/) | 可直接成像的伴星目标筛选 | [下载](direct-imaging/download.py) · [代码](direct-imaging/analysis.py) · [报告](direct-imaging/report.pdf) · [自检](direct-imaging/test_demo.py) |

## 使用方法

克隆仓库后，先进入课题子目录，再执行该目录 README 中的命令。原文中的 “repository root” 指相应课题目录。建议各项目使用独立 Python 环境。原始观测数据的下载要求见各项目说明。

~~~bash
git clone https://github.com/phillippro/Gaia-DR4.git
cd Gaia-DR4/stellar-occultations
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python test.py
~~~

部分原始说明引用完整工作包中的数据和中间结果。公开快照不包含全部观测输入、后验链或本地依赖。请按各子目录要求另行准备。根目录的 verify.py 用于语法检查和三个小型离线示例，另需安装 stellar-occultations/requirements.txt 中的依赖。

## 来源版本

以下为合并时的快照，原仓库后续提交不会自动同步。

- [Barnard-Star-Gaia-DR4 · 4e035f14](https://github.com/phillippro/Barnard-Star-Gaia-DR4/tree/4e035f144da3a0069934c846163c01745cbe69ae)
- [CD-35-2722 · c6898a37](https://github.com/phillippro/CD-35-2722/tree/c6898a37b481a0e56934378e934ca4911db1c315)
- [gaia-dr4-mutual-inclinations · c5e7e9b4](https://github.com/phillippro/gaia-dr4-mutual-inclinations/tree/c5e7e9b4c06b9acc9bee3c0564e01a90a29a0270)

