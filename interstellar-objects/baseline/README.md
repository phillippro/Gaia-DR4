# Gaia DR4 未识别移动源与星际天体回溯

数据快照与分析日期为 2026-12-23。压缩包含原样提取的 20,909 条 Gaia CCD 数据、按过境去重后的测光、轨道拟合结果、地面比对数据、星载窗口截取和源代码。主表在 `results/screening.csv`。初筛标签与固定源复核分列。40 组初筛异常均有至少一处固定源证据。没有保留可信星际天体候选。

## 运行

在 Linux x86-64、Python 3.12 上测试。安装系统的 g++、zlib 开发包、Pango、Noto CJK 和 DejaVu 字体。在解压出的目录中运行以下命令。建议先复制目录，复算会更新结果及日志。解压后可先用 sha256sum 核对快照。

```bash
sha256sum -c SHA256SUMS
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python tests/check.py
python tests/check.py --fit
bash reproduce.sh
```

- 默认流程从已有数据重算四个代表源、沿扫描速度、错位背景对照、星载窗口、局部扫描时刻、PS1 与 ZTF 匹配、总表和 PDF。必要的缓存已附入。缓存里的 16 个 FITS 是 ZTF PSF 星表。
- `bash reproduce.sh --full` 还会重建过境表，对所有 1,957 个源各算粗、细、严选三套网格，重算地面候选、22,472 次错位检验和多体解。使用已选的三份 MPC 局部数据、已有星载截取及静态天区检验，未重新下载档案。核心轨道拟合可用环境变量 WORKERS 调整进程数。Linux 多进程使用 fork。
- 单独重算源可在目录下启动 `PYTHONPATH=src python`，依次运行 `import fit`、`fit.init()` 和 `fit.fit(-4163570574, fine=True)`。不要同时运行多个会编译同一 cache/range.so 的进程。
- `python src/report.py` 将在当前项目根目录生成报告。报告中的研究叙述基于本次快照，图表及主要数表从 CSV 绘制。更换数据或阈值后需同步更新叙述、用于复查的特例和回归断言。

## 读取数据

```python
import pandas as pd
ccd = pd.read_parquet("data/ccd.parquet")
tr = pd.read_csv("data/transits.csv")
s = pd.read_csv("results/screening.csv", dtype={"tag": "string"})
alert = s[s.flag.str.endswith("ALERT")]
print(alert.groupby(["n_sm", "check"]).size())
print(s[s.cat == "itf"][["source_id", "tag", "sma_au", "ground_rms_arcsec"]])
```

请用有符号 64 位整数读取 source_id 和 transit_id，禁止先转双精度再转整数，尤其在电子表格中。MPC tag 按文本读取，保留前导零。

| 位置 | 内容和单位 |
|---|---|
| data/unidentified.csv 与 ccd.parquet | ESA SsoSource 中 type=5 的 1,957 行基本字段，SsoObservation 对应的全列记录。保留被质量筛选排除的行。|
| data/transits.csv | 标准观测按 transit_id 去重。n_good 只计同时通过 CCD 与过境一级质量的记录。G、BP 和 RP 按过境发布，未产生独立的逐 CCD 标定光度。|
| data/bundles.csv 与 linked.csv | 前者为星载 SSO 表里全部 type=5 记录，包括未能与本样本对应的分组。后者仅为由同一 transit_id 和 number_mp 对应到 1,957 源的 4,509 次过境。approx_g_mag 为星载估计。|
| results/screening.csv | 每源一行。n_sm、n_af、n_transit_std、n_ccd 依次为星载位置、参与似然的 AF 位置、标准过境、原始 CCD 行数。arc_h 为小时数。|
| results/orbits--fine.csv | Ppos12、25、40 为不同日心速度高斯权重下瞬时正能的条件概率。p_vinf20 是中间权重下 2ε 超过 400 km²/s² 的概率。ess 仅反映数值积分权重集中度。|
| results/orbits.csv 与 orbits--strict.csv | 粗网格和更严格的质量设置。后者移除二级过境的 AF，SM 误差增至 220 mas。|
| results/motion.csv | 过境内速度、线性跨过境预测及归一化差。单位为 mas/s。motion_by_source.csv 仅统计跨度至少 9 秒、含至少 3 个合格位置且标志为 1 的过境。|
| results/alerts_review.csv 与 background_review.csv | 按异常轨迹和位置分别列出 40 源、104 个位置的核查。repeat 和 PSfixed 是初次扫描与 PS1 的指示量。n_revisit 是对唯一遗漏源额外检查到的重复次数。n_fixed 计有证据的位置，非重复探测总数。|
| results/star_windows.csv、revisit.csv、star_controls.csv | 初筛异常附近的星载记录、额外回访与移位对照。revisit 的 which 按源 −4167726639 的时序从零计。偏移率不是正式假阳性率。|
| results/ground_test.csv 与 ground_followup.csv | 全部 5,618 个地面短弧拟合与 reduced 小于 10 的观测明细。联合只选 reduced 小于 3 的配对。测站代码见 data/obscodes.txt。|
| results/joint.csv | 地面候选、三过境异常和至少 10 次过境的长弧的多体局部解。n_ground 为合并的地面点数。E2lo 和 E2hi 为局部线性化高斯近似的 95% 区间。|
| results/windows.csv、coverage.csv 与 actual_scan.csv | 按行从零计 wid。指令扫描中心、实测 AF/XP 邻域覆盖、局部星载参考时刻。bracket 要求 AC 两侧有源，local 要求 30″ 到 120″ 环内有源。mad_s 仅是平面拟合残差内部尺度。|
| data/af_windows.parquet | 31 个文件截取的 1,953,412 行星载记录，含 wid、时差 dt_s、与移动星历的角距 sep（角秒）。未改变 CSV 截取中坐标的有效精度。|
| results/nearest_af.csv、nearest_sso.csv、recurrence.csv、ps1_iso.csv | 各数据块的近邻、小天体专用表近邻、跨扫描重现及 PS1 固定源比对。只有前两个表参与近邻选择，后两个用于排除。|
| data/ps1、data/ztf 与 results/ztf_points.csv | PS1 的原始响应中，空文件代表无源响应。ZTF 存档检索结果与逐帧核对，含下载 URL。|

### 字段和推断限制

- t0_tdb 和 emit_tdb 为 JD TDB 减 2455197.5。Gaia epoch 为同一起点的 TCB 日，地面 t 为 UTC 日偏移。x、y、z 及 vx、vy、vz 是发射参考历元的日心赤道坐标状态，单位为 au 和 au/day。ρ 以 au 计，vr 是相对 Gaia 的视线速度，单位 km/s。rho、vr、E2 后接 05、50、95 为第 5、50、95 百分位，采用 25 km/s 权重。E2 = 2ε，单位 km²/s²。V_model 对 1I、2I 分别取 Horizons 的 APmag、T-mag。
- flag 中 UNDERCONSTRAINED 和 POOR_FIT 不能用于轨道分类。BOUND_ALLOWED 表示仍允许束缚解。GROUND_BOUND_LINK 表示地面暂定关联。TWO_TRANSIT_ALERT 和 MULTI_TRANSIT_ALERT 仅指初筛。check 中 STATIONARY_CONTAMINATION 表示有同位置反复探测的独立证据，NOT_TARGETED 表示没有对该源做定向污染检验。
- 双过境短弧的后验常受先验主导。切向四维用局部高斯近似，速度先验按网格最优切向状态计算。dchi_bound 是有限网格上两类最小 χ² 的差。短弧估计值未作入境太阳系质心回推。浮点舍入后将概率限制在 [0, 1]。信用区间不含观测关联错误。
- 星载位置与 AF 的关联噪声以及同一过境的误差相关采用近似处理。轨道拟合未做完整相对论光偏折、彗星非引力项和光心漂移拟合。实际扫描由日志在局部拟合，不能复原全部星上分窗或精细姿态。三份 MPC 文件只覆盖部分档案，筛选可能漏掉极快或近距离目标。未进行完整的像素级注入恢复或密度上限估计。

## 从上游重新取得观测

如需更新数据，请复制项目至新目录并使用空缓存，保留 queries/files_*.txt、data/obscodes.txt 和目录层次。清理新副本中要更新的对应快照后再运行。网络下载量远大于本包，数据服务可能更新。MPC 大文件的本次 SHA256 及行数见 logs/itf.log、unnobs.log、comet.log。

1. 运行 `python src/extract.py`，再运行 `python src/prepare.py --refresh`。从 ESA 批量文件表拉取各分区，逐源核对行数。运行 `python src/horizons.py`、`python src/full_mission.py` 取得星历，已有同名文件会跳过。queries 下附精确的请求 URL。
2. 用 `python src/fit.py`、`python src/fit.py --fine`、`python src/fit.py --strict` 计算各组轨道。运行 `python src/mpc_data.py`，再运行 `python src/cut.py itf UnnObs CmtObs`，生成地面局部数据。依次运行 ground.py、control.py 和 joint.py。
3. 在 src 下依次使用 scan.py、onboard.py、snapshot.py、summary_af.py、actual_scan.py、recurrence.py。脚本均应从项目根目录以 `python src/脚本名.py` 方式启动。onboard.py 和 checkstars.py 在截取后删除其大块临时输入，因此只使用独立工作缓存。完整重建时使用同一发布版和参数，snapshot.py 默认核验 31 个数据块。
4. 运行 checkstars.py 和 revisit.py 获取背景窗口。随后按 reproduce.sh 的循环顺序计算巡天匹配与总表。重用同一发布版时可以直接使用随附的原始响应。部分脚本针对本次固定样本，重新筛选时要更新 revisit.py 的源号和 ps1_iso.py 的窗口选择。

数据由 ESA Gaia 与 DPAC、NASA JPL Horizons 和 DE440s、Minor Planet Center、MAST Pan-STARRS DR2、NASA/IPAC IRSA ZTF 提供。详细访问地址见报告、queries 目录和抓取程序。使用数据发表时请按各项目建议致谢和引用。
