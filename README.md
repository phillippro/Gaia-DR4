# Gaia DR4 研究项目 · Research projects

每个课题的目录包含独立的说明和代码。点击课题名称查看安装、数据准备和复现步骤。

| 课题 | 研究问题与方法 | 报告 |
| --- | --- | --- |
| [小行星掩星 · Stellar occultations](stellar-occultations/) | 将小行星过境轨迹与背景恒星交叉匹配，按遮挡概率排序，再联合拟合逐 CCD 测光与沿扫描方向的天测。百万次过境测试使用合成数据，真实档案接口仍待验证。 | [中文先导报告](stellar-occultations/Gaia_DR4_Occultations_v3.pdf) |
| [巴纳德星 · Barnard’s Star](barnards-star/) | 结合 Gaia 天测、Hipparcos 和历史视向速度，研究恒星运动拟合对冷行星信号的影响。比较相关噪声模型，并用圆轨道注入恢复评估灵敏度。 | [中文研究指南](barnards-star/Barnard_Star_Gaia_DR4_CN.pdf) |
| [CD−35 2722 B](cd-35-2722/) | 检验 Gaia 能否独立确认褐矮星周围的 171 天视向速度信号。联合分析 23 次视向速度观测与 16 次 Gaia 过境，估计伴星质量及轨道倾角的条件限制。 | [研究报告](cd-35-2722/results/CD35_2722_DR4_Epoch_Report.pdf) · [限制图](cd-35-2722/results/limits.pdf) |
| [行星系统互倾角 · Mutual inclinations](mutual-inclinations/) | 使用 [49 个宿主星的清单](mutual-inclinations/hosts.csv) 设计统计检验，研究控制周期和观测到的行星数后，内侧凌星行星的质量是否与外侧巨行星的轨道对齐程度有关。 | [研究方案](mutual-inclinations/Gaia_DR4_Mutual_Inclinations.pdf) |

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

## 来源版本

以下为合并时的快照，原仓库后续提交不会自动同步。

- [Barnard-Star-Gaia-DR4 · 4e035f14](https://github.com/phillippro/Barnard-Star-Gaia-DR4/tree/4e035f144da3a0069934c846163c01745cbe69ae)
- [CD-35-2722 · c6898a37](https://github.com/phillippro/CD-35-2722/tree/c6898a37b481a0e56934378e934ca4911db1c315)
- [gaia-dr4-mutual-inclinations · c5e7e9b4](https://github.com/phillippro/gaia-dr4-mutual-inclinations/tree/c5e7e9b4c06b9acc9bee3c0564e01a90a29a0270)
