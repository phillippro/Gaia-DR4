# 真实观测数据获取与预处理

[项目首页](README.md) · [共用下载器](archive.py) · [缓存复验记录](VALIDATION.md)

从完整仓库或完整打包目录运行，各课题的 download.py 依赖上一级的 archive.py。建议 Python 3.11 或 3.12。安装依赖后，先用默认小样本核查。下例是 Luhman 16。

~~~bash
cd luhman-16
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python download.py --out observed
python run_joint.py --data observed --out joint_fit
python plot_joint.py
python verify_results.py --run joint_fit
~~~

Luhman 16 的 [联合程序](luhman-16/run_joint.py) 从原始历元表和 CCD 表读取两个分量，选取每次过境至少 4 个 AGIS 采用的 CCD，保留单分量过境。首次运行另下载 [Bedin 等（2017）预印本](https://www.media.inaf.it/wp-content/uploads/2017/06/preprint_MEDIA-INAF.pdf)，在 `observed/bedin2017.pdf` 校验 SHA-256 并读取表 7。主拟合使用 F814W，F606W 用于滤镜对照。已有两个归档的本地缓存后，可在 `download.py` 和 `run_joint.py` 命令后分别加 `--offline` 重放。

[逐次重拟合实验](luhman-16/refit/README.md) 使用同一批输入文件，在每块 CCD 和每次 HST 曝光的时刻注入信号，重新汇总并拟合双星轨道及噪声。完整计算还需 C++17 编译器和 Make。核对已发布的质量上限表只需在 `luhman-16/` 下执行 `python refit/verify.py`。详见[复现步骤](luhman-16/refit/REPRODUCE.md)。

原有 `python analysis.py --input observed/input.csv --out real_fit` 仍可运行一维先导实验。联合拟合的分量标识、过境筛选和模拟假设见[实测报告](luhman-16/RESULTS.md)。

## 选择项目

|目录与指南|实测数据入口|分析路径|
|---|---|---|
| [luhman-16](luhman-16/README.md) | [Gaia 下载](luhman-16/download.py) · [HST 提取](luhman-16/observations.py) | [联合轨道拟合](luhman-16/run_joint.py) 和一维先导实验 |
| [gj229](gj229/README.md) | [下载程序](gj229/download.py) | 自动输出诊断表，完整模型需补充数据 |
| [epsilon-indi](epsilon-indi/README.md) | [下载程序](epsilon-indi/download.py) | [双星联合拟合](epsilon-indi/RESULTS.md) · [三源天测与成像复验](brown-dwarfs/companion-data/README.md) · [模拟回收检验](brown-dwarfs/epsilon-indi-checks/REPRODUCE.md) |
| [epsilon-eridani](epsilon-eridani/README.md) | [下载程序](epsilon-eridani/download.py) | 可直接运行 input.csv 先导拟合 |
| [wide-binaries](wide-binaries/README.md) | [下载程序](wide-binaries/download.py) | 可显式运行情景分析，正式模型需补充数据 |
| [wd-accelerations](wd-accelerations/README.md) | [下载程序](wd-accelerations/download.py) | 自动输出诊断表，完整模型需补充数据 |
| [neutron-stars](neutron-stars/README.md) | [下载程序](neutron-stars/download.py) | 可显式运行情景分析，正式模型需补充数据 |
| [gold](gold/README.md) | [下载程序](gold/download.py) | 可显式运行情景分析，正式模型需补充数据 |
| [obliquity](obliquity/README.md) | [教学下载程序](obliquity/download.py) · [研究数据与复现](obliquity/outer-companions/REPRODUCE.md) | 303 颗主星的交叉匹配、Gaia 历元分析和轨道模拟可离线核验。教学样例的情景参数另列。 |
| [xray-binaries](xray-binaries/README.md) | [下载程序](xray-binaries/download.py) | 自动输出诊断表，完整模型需补充数据 |
| [kepler-long-transits](kepler-long-transits/README.md) | [下载程序](kepler-long-transits/download.py) | 可显式运行情景分析，正式模型需补充数据 |
| [direct-imaging](direct-imaging/README.md) | [下载程序](direct-imaging/download.py) | 可显式运行情景分析，正式模型需补充数据 |

## 查询、缓存和复验

- 在每个项目目录运行 python download.py --help。--stage download 仅拉取数据并解析档案表；--stage prepare 只读已有 CSV；默认 all 依次执行。--offline 会先验证缓存再解析，不会伪造缺失数据。--out 指定独立工作目录。重复命令优先使用本地缓存。要更新数据请创建新目录。
- observed/cache 下每个响应都有 JSON，记录 URL、UTC 下载时间和内容 SHA-256。URL 保留实际 ADQL 及公开源 ID。发布结果时记录查询、质量切割与档案版本，不要提交缓存、凭据、未公开数据或未授权星表。网络失败会重试。若请求超时，复跑相同命令。若提示校验失败请检查文件完整性，另建目录下载。
- --limit 的默认值是 50，脉冲星为 5。对宽双星是目录对数，对白矮星是候选上限，对 NASA 行星样本是去重 DR4 主星查询数，对脉冲星是视场数。选定的近邻目标、Kepler 和 X 射线双星不随该值全面扩样。前若干行仅用于验证，未作随机抽样。圆锥若达到 200 行将自动扩大至 10000 行，仍触顶则停止。VizieR 计时表上限设为 400000。
- NASA 的 PS 使用默认文献行。linked.csv 按明确的 DR4 ID 左连接，未关联的行不删，不能据此宣称全部有 Gaia 测量。行号只在同一次下载中有效，使用校准表前核对目标名。Kepler 和宽双星额外仅查询前三个视场。源 ID 请保存为字符串，禁止在 Excel 中转成浮点数。补充表除主键外只填模板字段，核对实际合并行数。
- --source 可重复，例如 python download.py --source 5353626573566855040 --out new_run。它在课题默认查询之外下载额外源并生成逐 CCD 和过境表，不会擅自将它们合并为物理双星。并非每颗星都有可用的逐历元产品。未获取数据不能视为零信号。
- 主流程不覆盖外部星历、注入恢复标定、图像级去混光或完整的联合后验。论文分析前须确认质量标志、系统误差、参数定义及独立数据约束。与原有 PDF 的区别是这里处理真实观测，PDF 中展示的数字仍是合成示例。

## Gaia 沿扫描方向的处理

[ESA TAP](https://gea.esac.esa.int/tap-server/tap) 提供 DR4 星表，逐历元天测走 [DataLink](https://gea.esac.esa.int/data-server/data) 的 EPOCH_ASTROMETRY、DATAMODEL_GAIA、CSV。程序展开 10 元素数组，跳过 SM，保留 AF1–AF9 上有限、正误差的测量。day 为 Gaia 处 TCB 自 J2010.0 起算的日数，pa 为度，al 与 err 为 mas。flag 与 used 均保留，默认未剔除全部 AGIS 弃用点，必须再做只保留 used 的敏感性试验。

每次过境至少保留 3 个 CCD。组内位置和形式误差取中位数，不能假定同一过境的 CCD 完全独立。对每源拟合局部两轴位置、自行、二次项和视差，投影采用 sin(pa)、cos(pa)。resid 是该近似模型的残差，不是官方轨道解。al_periods.csv 通过增加沿扫描投影的两轴正弦和余弦项计算条件改善 gain，rank 和 condition 用于检查秩亏与病态。不同源对应不同切点，长期或大角距研究需严格转换。请用独立轨道、过境重采样与模拟检验峰值。

## 数据来源与引用

- [ESA Gaia DR4 数据模型](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) 和 [Gaia 致谢要求](https://www.cosmos.esa.int/web/gaia/credits)
- [NASA Exoplanet Archive TAP](https://exoplanetarchive.ipac.caltech.edu/TAP/) 和 [VizieR](https://vizier.cfa.harvard.edu/) 的各原始出版物，详见各目录。
- [ATNF Pulsar Catalogue](https://www.atnf.csiro.au/research/pulsar/psrcat/) 和 [BlackCAT](https://www.astro.puc.cl/BlackCAT/) 的文献与版本。
