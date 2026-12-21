# Kepler 双次凌星的周期筛选

[总目录](../README.md) · [研究报告](report.pdf) · [Python](analysis.py) · [离线自检](test_demo.py)

两次凌星之间漏掉了多少个周期？

将中心间隔除以每个候选整数。采用圆轨道、小行星半径和短时长近似预测持续时间。固定质量与距离，令天测振幅正比于周期的三分之二次方。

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

[数据入口或方法文献](https://archive.stsci.edu/missions-and-data/kepler) · [Gaia Archive](https://gea.esac.esa.int/archive/)

从相同时间系统的光变曲线量出两个中心和总时长。使用独立恒星密度及天测振幅估计。每行一个目标，所有日期统一用 BJD_TDB。

以 demo/synthetic.csv 为格式模板。以下是首行模拟输入，不是观测数据。所有字段均为数值，逗号分隔，小数点使用英文句点。ID 先映射到短整数，单独保存原始标识对照表。

~~~csv
t1,t2,duration_h,err_h,rho,b,alpha1,alpha_obs,err_mas,after,nmax
2455000.0,2455720.0,12.0,1.0,1.4,0.4,0.08,0.1,0.06,2461500.0,20
~~~

t1、t2、after 单位日；duration_h、err_h 小时；rho 为 g/cm³；b 为冲击参数；alpha1、alpha_obs、err_mas 为一年周期下预期振幅、观测振幅和误差，单位 mas；nmax 为最大周期数。

~~~bash
python analysis.py --input observations.csv --out trial01 --seed 42
~~~

脚本读取已整理的 CSV，不会自动下载或转换档案原表。真实输入下种子仅影响随机步骤。先核对单位、符号与行粒度，记录数据版本、查询和排除规则。缺列时核对大小写，非有限值或非正误差应先查来源，不能用零填充。矩阵奇异时检查重复列、历元数量和相位覆盖。

## 输出与验收

results.csv 字段为 `pair, cycles, P, T_h, alpha, chi2, next, start, end`。

pair 从 0 编号。P 为天，T_h 为小时，chi2 为两项标准化残差平方和。next 为 after 后首个中心，start 和 end 为按理论时长给出的边界。

模拟基准（种子 42，1 行输入）对应报告第二页的“不同周期别名的联合评分”。P = 360    /    chi2 = 0.1385。以下检查中的 d 是结果表。

~~~python
assert d.iloc[0].P==360
~~~

## 学生实验

1. 用原样模拟文件复跑，核对表头、样本数和报告图。
2. 把每个别名的中间凌星叠加到 Kepler 有效曝光掩码，排除本应明显检出而缺失的事件。用真实天测采样重算每个周期的似然。
3. 提交原始数据出处、清洗脚本、基线与对照结果、诊断图及一个可能推翻结论的检验。不要提交受限观测文件。

窗口未包括星历误差和站址可见性。单次凌星没有整数周期约束。偏心率、冲击参数和伴星质量需要联合边缘化。

[原研究提纲（英文）](outline.md)
