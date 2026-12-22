# 白矮星的 Gaia DR4 加速度与 OpenOrbit 轨道复核

[仓库总目录](../README.md) · [中文报告](WD_OpenOrbit_DR4_CN.pdf) · [153 个无天测轨道源](data/acceleration_no_orbit.csv) · [46 个复核源](data/screen.csv) · [12 个逐历元重拟合](data/refits.csv)

2026-12-22 研究快照。数据来自 ESA Gaia / DPAC、El-Badry 等的 OpenOrbit v2.4 和组内已有的颜色星等筛选。白矮星身份为测光候选。未取得足以作逐源排除的独立光谱、外部红外测光或时序 RV，不能排除双白矮星。4 个低质量待查源均有双白矮星光心模型，尚无可靠行星或褐矮星。报告中的 J、W1 和速度半振幅是预言值。

## 怎样读这几个样本

- [wd_acc_base.csv](data/wd_acc_base.csv) 固定此前宽样本中 archive_origin 为 nss_acceleration_astro_main 且 wd_role 为 single_source 的 171 个白矮星候选。只取原表整数 wd_source_id。原始宽样本的 3,460 条系统或分量记录包含已分辨双星，不是单源计数。本次不重建先前的宽样本选择函数，也不声称这 171 个源是全天所有白矮星。
- [acceleration_audit.csv](data/acceleration_audit.csv) 列出上述 171 个 JerkColour 记录的交叉结果。13 个有 NSS 替代轨道，158 个无 NSS 天测轨道，其中 5 个有 OpenOrbit 轨道，153 个两表均无天测轨道。153 个中 152 个通过旧表 high_quality_cmd_wd 标记。has_oo 包括有警告的轨道。
- [wd_parent.csv](data/wd_parent.csv) 用 OpenOrbit 校正视差复现冷却序列上的 455 个无标志源。9 个匹配独立加速度表，其中 6 个还有 OrbitalAlternative。多轨道表中另有 4 个含加速度项或变化率的解。solutions 中 acc:Acceleration 表明在加速度表中命中，具体类型以 acceleration_audit 的 solution_type 为准。
- [wd_missing.csv](data/wd_missing.csv) 为其中 43 个未匹配 NSS 天测轨道及加速度记录的源。本次 43 + 3 与论文 44 + 2 有一例分类差。缺少论文的逐源分组标签，不能判定是哪一个源。筛查合计 46 个，未把“无匹配”解释为完全没有任何 NSS 记录。
- NSS 只查 nss_two_body_orbit、nss_multiple_orbits、nss_acceleration_astro 及各自的补充表。按 Orbital / AstroSpectroSB1 / AstroSpectroSB2 / VIMO、其他 Orbital 开头的类别、加速度、无匹配依次归类。没有排除单独的光谱、食双星、已分辨或其他变光解。G < 18 用于交付加速度候选，不是轨道表的星等限。
- [selection.json](data/selection.json) 和 [input_hashes.csv](data/input_hashes.csv) 记录本轮使用的行数及 311 个 OO 分片与 NSS 文件的 SHA-256。读取了覆盖 4,141,690 个源的 38 列本地分片。原始 175 列 FITS 本轮网络重试未完成。不要将分片哈希解释为本轮完整 FITS 校验。不同 Parquet 写入器的文件散列可以不同。

请用十进制字符串或 int64 读入 DR4 编号，避免电子表格与浮点数舍入。不要用旧版 Gaia 的编号直接匹配 DR4。

## 离线核验与重拟合

建议 Python 3.12。只核验结果与重拟合时，无需连接数据服务器。运行下列命令的工作目录是 wd-openorbit。报告使用 WeasyPrint 70.0、Pango 和 Noto Sans CJK SC 字体。Linux 可安装发行版的 fonts-noto-cjk 和 Pango 依赖。不要启用 Python 的 -O 优化选项。

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python validate.py
mkdir -p work/replay
cp data/* work/replay/
OPENBLAS_NUM_THREADS=1 python orbit.py --out work/replay
python validate.py --root work/replay
# 可选，重绘本目录固定快照的中文 PDF
python report.py
~~~

复核 12 个源的报告快照保存了合并的 942 条过境。epochs.csv.gz 包含 t_ast_yr、psi、plx_factor、ast_obs、sigma 等，时间用相对年，扫描角为弧度，角位置和误差为 mas。epochs_log.csv 记录 1,059 条原始过境的筛选、观测误差倍率、模板分数和本地拆分文件哈希。predictions.csv.gz 增加模型预言的沿扫描方向位置。refits.csv 中 dbic7 / dbic9 是七或九参数模型减轨道模型的 BIC。wins 为五段条件检验中预测损失较小的段数，gain 是相对于按训练集 BIC 选择的最佳多项式模型的总预测损失降低比例。分段重拟合局限在全样本最佳周期的 0.55 至 1.80 倍，不能用于独立发现显著性。没有加入额外抖动或透视加速度，也没有复刻 AGIS 十参数处理。

## 从上游星表重新生成

下列步骤需要外网和额外磁盘。下载器使用公共 Caltech Box 地址、HTTP Range 和 SHA-256 校验。默认文件 OpenOrbit_v2.4.fits 大小 5,214,430,080 字节。服务不支持 Range 时可手工放入对应原文件，再用同一命令验证。ESA TAP 访问遇到超时可重跑。源数或版本变化会触发断言，请检查数据版本及下载完整性。

~~~bash
OO_WORKERS=3 python upstream/get_openorbit.py
python upstream/read_oo.py
python upstream/gaia.py 2
python select_sample.py stage/oo stage/nss work/rebuilt
python acceleration.py data/wd_acc_base.csv stage/oo stage/nss work/rebuilt
python cooling.py --src work/rebuilt/wd_parent.csv --root observ --out work/rebuilt
python diagnostics.py --root observ --out work/rebuilt
~~~

cooling.py 首次运行下载 WDPhotTools 的 Montréal 2021 DA、DB 表并校验 Git blob。可预置 observ/DA.txt 与 observ/DB.txt。screen.csv 的 fm 为太阳质量单位的光心质量函数。Mj_M1_0.60 是暗伴星假设和固定主星 0.60 太阳质量下的木星质量数，dark_Mj 使用单星冷却网格估计。lo1_045 和 hi1_080 组合主星质量 0.45 或 0.80 与轨道各量正负一个误差的端点，不能当作后验区间。cooling_fits.csv 另列消光敏感性，非零消光只对最低质量函数组计算双星模型。double_score 是三个量的加权残差平方和。followup.csv 给出四组模型的后续观测预言，bp_rp_minus_2g 指 BP + RP − 2G，仅有完整三波段时列出观测值。

## 继续补齐逐历元与光谱

~~~bash
python -m pip install gaiamock==1.1.0
python acquire.py epoch --batch 12 --root observ
python acquire.py xp --batch 4 --root observ
python acquire.py gaia --batch 6 --root observ
mkdir -p work/expanded
cp data/screen.csv work/expanded/
python reduce.py --root observ --src work/expanded/screen.csv --out work/expanded
OPENBLAS_NUM_THREADS=1 python orbit.py --out work/expanded
~~~

acquire.py 以本次 46 个编号为目标，按完整单源文件续传。服务错误时可减小批量，重跑会跳过已落盘的单源文件。每批核对返回源数，未返回不等于无数据。reduce.py 只处理成功取得的过境表，若未能取得新数据，可直接使用离线文件。固定报告与 validate.py 只适用于本次快照，新样本应另作统计。本次未验证 XP 下载成功，下载程序只保存原始 XP 连续谱系数。后续须做带协方差的光谱校准、邻源核查、三维消光与多波段联合拟合，不能将系数直接当作通量。光谱质量和白矮星冷却演化仍须独立验证。

## 参考资料

- [ESA Gaia DR4 / AGIS 交付条件](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_proc/ssec_cu3ast_accel_solutions.html) · [NSS 处理流程](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_processing.html) · [加速度模型](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html)
- [OpenOrbit, El-Badry et al. (2026), §5](https://arxiv.org/pdf/2612.30798) · [gaiamock](https://github.com/kareemelbadry/gaiamock)
- [Montréal 白矮星冷却模型](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) · [WDPhotTools](https://github.com/cylammarco/WDPhotTools)

使用数据时请引用原始星表、模型与软件，并致谢 ESA Gaia 任务和 Gaia Data Processing and Analysis Consortium (DPAC)。
