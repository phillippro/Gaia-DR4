# G3425 伴星模型复算包

2026-12-19。主结果见 results/full.csv，其中前九行依次给出红团簇、类星体转移和放宽误差三种假设下的直接拟合。每行都是一个数值极值。结果不能视为模型概率或星体类型的确认。

## 运行

在解压目录使用 Python 3.11 以上和 numpy>=2、scipy、pandas、astropy、lxml。无需联网。
运行 python run.py 后运行 python examples.py 即可复算主要结果。在干净的复算目录中已执行前一命令。geom、jk、weighted、line_test、full 五个 CSV 均与原计算逐字节一致。results/ 内为报告对应的留底。不同版本优化器可能落入邻近极值。程序只读取本地受信任的分析文件。请在独立空目录解压，避免读取第三方同名缓存。

- geom.py 拟合 81 次过境及 20 个夜均 RV，自由拟合未校正视差和角半长轴。geom.csv 中 pi 为未校正视差，z 为纯暗所需偏移，H 是倾角修正后的质量函数。jk.csv 是逐组删除结果。orbit.npz 中 q 依次为 P、K、e、i（度）、未校正视差、角半长轴、a1、纯暗视差、纯暗所需 z、质量函数及 H。prop 为 q 的协方差矩阵。
- weights.py 从之前的宽温度单发光体模型链重加权，四个 chain 文件的参数按 P、K、e、ω、平均经度、倾角、升交点、真视差、AL 额外散布、RV 额外散布、T1、R1、logg、E(B−V)、z、fG、T2 排列。链内角度用弧度。weighted.csv 中 old、cf、cfuv 分别指原结果、加入 CFHT RV、再加入纯光球 UVM2，两端分位数为 16% 和 84%。cf1、cf5 变更 CFHT 夜均速度误差。光球温度先验区间 5500–7500 K。脚本复用先前链，不重新运行 MCMC。
- lines.py 对 2 夜原始文本的 Mg b 切片和 PHOENIX 模板计算固定线芯约束。obs 是实测归一化流量，model 是伴星模板在该波长的残余，maxf 是忽略误差时允许的局部连续谱光比上界。表中 primary 是取局部 f=0.255 时反推的主星流量。diff 与 arch 表以及 wide/combined、refined 是前期 CFHT 差谱与 LAMOST 实验的辅助结果，此包不重跑 FD3。
- testfull.py 以多起点方式对逐次过境和逐夜 RV 直接优化，发光星同龄。stellar.py 包含等时线、通带和零点算法。expanded.csv 是补充起点，另可选运行 python testms.py 重建该表，包括不同质量或温度附加系统误差测试，该步骤采用局部轨道协方差近似和双侧 UV 误差。另可选运行 python stellar.py 获得更多局部近似测试。二者和直接拟合的 D 不能混用。
- full.csv 中 mix 为一颗发光星和一个暗质量，dark 为全部暗，msms 为两颗等质量普通主序星。m1、m2、m_ms、m_dark 依次为红巨星、伴星侧总质量、单个发光成员、暗成员质量，以太阳为单位。f 为 F2,G/F1,G，pi 为真视差，z 为拟合零点（mas），UV 为两个或三个光球合成的 UVM2 等效微央斯基。pos 允许非负紫外额外来源，none 完全不使用紫外，tight 将巨星先验收紧到 4984±25 K、2.63±0.05 dex。score 是 D，包含 C_geo（相对自由几何解）、C_phot、C_star、C_cal、C_uv、C_pen（插值范围越界惩罚）。base 是几何解原始卡方。只在同标定同误差行间比较。多个极值、参数数目和先验体积均影响选择。未拟合内轨道、光谱污染、双星演化和逐像元似然。
- examples.py 给出内周期预言、主星洛希瓣、近似蓝光比、单星光度和 K2 核查。这里的周期只用于计算预言。

## 来源和口径

Gaia DR4 源 3425577610762832384，本项目已下载的 ESA/DPAC EPOCH_ASTROMETRY 存于 wide/sed/epoch。Wang et al. 2024 (doi 10.1038/s41550-024-02359-9) 红端 RV 见 wide/sed/rv.csv。CFHT RV 和两夜谱段由团队提供。rvs.csv 用逆方差合并同夜速度。光学均值、2MASS、SVO 的 Gaia DR3 代理通带和 Swift UVM2 通带沿用项目文件。UVM2 采用所提供草稿数值，未再提取图像。cal.csv 是 29 个有效参考星的散布统计。matches.csv 为 Gaia 与 APOGEE DR17 RC 的匹配，基准使用 3 度内 11 星，算法见 rc_calibration.py。类星体转移采用前期估计的高斯约束。各星专属的过境原文件未重复打包。

模型为 MIST v1.2 v/vcrit=0.4（https://mist.science/model_grids.html），选取太阳和 -0.25 两种金属丰度的基本等时线子集，表列 eep、log10 年龄、初始与当前质量、光度、温度、半径、log g 和演化阶段。以年龄与演化序号插值，报告主模型采用 [Fe/H] = -0.12。CK04（https://ssb.stsci.edu/trds/grid/ck04models/）用太阳与 -0.5 网格在通带流量上插值，巨星和伴星大气光谱使用固定 log g 2.5 和 4.0。CCM 消光取 Rv = 3.1。PHOENIX-ACES 高分辨模板选自 Göttingen 光谱库，太阳丰度、log g 4。所有轨道质量按 au、Julian 年与太阳质量的近似开普勒关系计算。只供项目研究复核。
