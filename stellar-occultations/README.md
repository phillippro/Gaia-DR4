# Gaia DR4 小行星掩星搜索

## 2026-12-22 实测更新

[中文 PDF 报告](Gaia_DR4_Occultations_v3.pdf)　·　[两条实测流程和复算说明](dr4/)　·　[候选及错位对照](dr4/results/audit_events.csv)　·　[注入与恢复](dr4/results/recovery.csv)

已完成 1,045,761 次真实小行星过境的背景源匹配。用 JPL 星历复核 44 对短弧近遇，并用独立的扫描回算对 30 颗小行星进行了补充搜索。三次有直径依据的标称穿越均缺少可确认的恒星减光。实测代码、数据覆盖范围、误报口径和限制见 [dr4](dr4/README.md)。

## 早期合成测试与原型操作手册

以下为历史方法及原型接口说明，保留用于复现旧测试。请使用上面的 dr4 目录重跑本次实测。

本包执行大样本筛查和候选级联合拟合。默认目标为至少 1,000,000 次通过短弧筛选并已查询背景星的独立小行星过境。它不是已下载的 Gaia 数据集。离线测试用合成数据，尚未在真实服务器端完成端到端验证。

## 1. 安装与离线检查

建议 Linux/macOS、Python 3.11、稳定网络、可写 SSD。先在解压后的 stellar-occultations 目录执行。Windows 可用 WSL，或以 .venv\Scripts\activate 激活环境。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -U pip
python -m pip install -r requirements.txt
python test.py
python survey.py --help
```

test.py 创建临时目录，模拟跨越 RA=0 的轨迹、18 位 ID、断点重启、100 秒重心改正、10 个天测位置和 9 个 AF 测光点、掩星与无掩星两种情况，并运行绘图审计。末行应为 PASS。它使用同一生成和拟合模型，只检验程序一致性。可选运行 python stress.py，写入 900 万条合成 CCD 行、100 万过境，临时文件结束后自动清除。每万次仅模拟一条背景配对，不测试真实查询性能。建议至少预留 5 GB 用于此测试。

## 2. 先跑小批再扩展

```bash
python survey.py survey run01 --batch 20 --goal 1000 --top 30
python review.py run01
du -sh run01
python survey.py survey run01 --batch 20 --goal 1000000 --top 100
python review.py run01
python survey.py fetch run01
python survey.py fit run01
python review.py run01
```

第一次运行一定检查 b000000 内各表。观察每批耗时和大小，按已用空间 × 1000000 / usable × 2 估算空间，另留 FITS 空间。若网络可靠，可另开 run02 用默认 --batch 100 减少请求。每批通常三次异步 TAP 请求，串行提交。勿同时对同一目录写入。长任务可用 tmux。所有 ID 按整数读写，避免电子表格改写末位。

survey 以 ESA TAP 为默认服务，按 sso_source.source_id 游标翻页，只选 number_mp>0 的已编号对象。按每批完整 source_id 列表查 sso_observation，不把 CCD 页边界当过境边界。检查 observation_id 不重复。每组至少 5 条有效位置，首尾间隔至少 15 秒且小于 60 秒。最后一批完整处理，所以可能略超目标。没有背景星也计入成功查询的过境。无自行、视差、误差或 G 星等的配对可能无法评分，见 pairs 和 scored 的差额。按 ID 取样不保证全天天区或尺寸分布无偏。

每批保存 ids.csv、sso.csv、tracks.csv、stars.csv、rank.csv 和 done.json。原始下载只选择分析所需列。脚本用临时文件原子写入，重跑同一命令跳过已完成批次。异常退出时先读日志，未完成批次可复用已写表。更换参数、数据版本或计算方法时用新目录。可增加 --goal 或修改 --top。不要缩小 goal 后继续使用原目录的审计总数。新目标表生成后重新 fetch、fit。旧图不自动清理，以当前 fits.csv 为准。

review.py 复核批间 ID 范围、批内独立键、计数和概率，写 audit.csv。验收要求 usable 合计至少 1000000，不能用 rows、unique、pairs 替代。另查各批空结果率，人工抽查单个天区。若无目标，勿将空表解读为天体不存在。

## 3. 交会与条件概率

1. 以 (source_id, transit_id) 分组，TCB 时间原点为 JD 2455197.5 天。在局部东、北平面以最小二乘拟合匀速短弧，t0 为平均日，vx、vy 为 mas/s。默认按轨迹中点上传 5 角秒圆锥，用 TAP_UPLOAD.paths 与 gaia_source 做服务器端空间匹配。idx 仅在批内有效。快速近地小行星、极区和大自行星可能漏检。检查 speed × 最大时间偏移 + 自行位移 + 视差是否小于圆锥半径，放大 --cone 复跑比较。默认未做光偏折、透视加速度及全协方差反演。
2. 用参考历元、自行和 Gaia 重心位置投影视差。x0、y0 为 t0 时小行星减恒星的东、北偏移（mas），tc 为最近时刻相对 t0 的秒数，b 为有符号冲击参数（mas）。f 为小行星与背景星 G 通量比。sigma 为各向同性近似误差，合并两轴随机误差、短弧外推误差、系统误差、恒星参数误差及 --floor 10 mas。它未经实测校准。坏 CCD、混光偏差、测量相关性和同源识别仍需逐例核查。
3. 默认 --radius 7 为假设角半径（mas），不是直径。assumed=True 只作条件演算。不要把 sso_observation.angular_size 的 pixel 数当 mas。建议用独立直径和对应 Gaia 距离计算 radius_mas = 206264806.247 × D_km / (2 × range_km)。按 radii_example.csv 列名准备数值文件，每个键唯一。未匹配行回退到默认值，非正半径不评分。

```bash
python survey.py survey physical --radii radii.csv --goal 1000000 --top 100
```

可先用默认半径下载，再复制每批的 ids.csv、sso.csv、stars.csv 到新目录相同批号下，保持批量、服务和锥半径不变，不复制 done.json、tracks.csv 或排名。用新半径重算。若只研究实测半径，请仅保留 assumed=False 的目标并按 p_trigger 重建 targets.csv，保留所有列。

4. p_geom 假设沿轨、横轨独立正态误差，计算 |b| 小于半径且事件中心位于首尾曝光跨度内的概率。p_trigger 在此基础上将横向正态分布按条件分位数取 128 点，对每个弦长计算满足降幅至少 10% 的事件中心时间窗并集，解析积分沿轨时间概率。用 SSO 各 CCD 实际中心代替尚未取得的恒星曝光中心，初筛统一曝光 4.42 秒。按 p_trigger、p_geom 降序排列，targets.csv 只含正触发概率。极小尾部概率可能数值归零。sum(p_trigger) 是所评分配对的理想条件期望，未含窗口分配、完整性、噪声、衍射、有限星盘或仪器损失。不要当作实测发生率或可靠检出数。

## 4. 获取逐 CCD 数据与联合拟合

fetch 按 targets.csv 中去重后的 star 逐星调用 ESA astroquery Gaia.load_data，分别请求 EPOCH_PHOTOMETRY_CCD 和 EPOCH_ASTROMETRY。已存在的 FITS 跳过，失败写 failed.csv。重跑 fetch 可补缺。若服务响应格式变化或网络中断，可用 AIP Gaia Data Delivery 按背景星 source_id 导出每星单独的 FITS 二进制表（一次请求最多 1000 个 ID），放在 run01 根目录，命名为 纯数字星号_EPOCH_PHOTOMETRY_CCD.fits 和 纯数字星号_EPOCH_ASTROMETRY.fits。不要使用小行星 ID。若导出多星，先用 astropy.table.Table 按 source_id 分开。保留官方数组列和单位。切换 --tap 只影响 survey，不影响 fetch。

fit 在距小行星 t0 前后 60 秒内找唯一恒星过境，再用恒星自身 transit_id 配对两表，不能直接套用小行星 transit_id。天测 obs_time_tcb 为 J2010.0 起的 ns，先加 obs_time_bary_corr 后与测光 af_obs_time 的重心日匹配，容差 0.3 秒；拟合仍用 Gaia 处的时间。检查 dt_check 是否集中于零。AF1 至 AF9 对应测光索引 0 至 8，天测含 SM 时跳过首项。默认仅用 gates 整字节为 0 的未门控点，至少 6 个有效配对，至少 3 个其他测光过境估计基线。其他门控可通过 fit 的 --gate 和 --exp 秒数单独配置，勿把不同曝光混用。

每个 CCD 的模型为归一化总通量 B(1−q+f)，AL 坐标 C+kt+ρ_AL f/(1−q+f)。q 为方波和曝光窗重叠比例，ρ_AL 为小行星相对恒星的东、北偏移按扫描位置角正弦和余弦投影。假设小行星全部进入同一窗口且亮度恒定，短弧线性运动。centroid_pos_al 是局部坐标，常数和斜率为干扰参数。比较无掩星和掩星模型，固定半径与速度，用多起点拟合 B、f、C、k、tc 和 b。两通道各用自由度 4 的 Student t 误差，默认附加 1% 和 1 mas 底噪。对 B、f、tc、b 加高斯约束。未建模通道间相关性。

fits.csv 中 delta_score 是两倍带先验目标函数差，越大越值得复核，并非贝叶斯因子或显著性。duration 为秒，b_fit 为 mas。REVIEW 仅表示拟合完成。其他状态记录错误原因。逐例 CSV 保存原数据、标志与两模型值，review.py 生成 PNG，连线只为引导阅读。若图中通量或光心基线明显不符，先检查是否分窗，不应强行解释为掩星。

## 5. 排错与研究验收

- DNS、HTTP 503 或超时：检查网络和 TAP 服务，稍后同命令续跑。支持 --tap 指定提供相同 DR4 表、ADQL、异步 TAP 及 TAP_UPLOAD 的镜像。先用小批验证表权限和字段。--schema 默认 gaiadr4。上传内容仅为轨迹中心与批内编号。
- 若收到 OVERFLOW 或达到 --cap 200000，改用更小 --batch 和新目录。若服务器不支持上传，换支持 TAP_UPLOAD 的服务。中断后不要人为创建 done.json。
- 无匹配时检查 SSO 和恒星的实际时间、视场、参考系、门控和有效 AF 数。若没有足够基线或独立轨道资料，保留未决。空表、缺窗和失败记录均不能作为零检出。
- 首次组会给出 audit.csv、半径来源、前 20 例的独立星历及 Gaia 视角影带、通量与 AL 图、失败统计。检查原始质量标志、截窗、邻星、同时同 CCD 对照、错位星历以及轨迹拟合残差。用排除交会段的独立轨道重新预测，避免同一混光偏差同时进入预测和验证。用真实噪声注入恢复和全流程错位实验标定阈值，再判断是否有可靠事件。
- 本包不包含 JPL 轨道协方差抽样、图像级窗口模型或全巡天假阳性标定。不得仅凭排序或正分数发布掩星发现。

## 6. 参考与测试范围

- ESA DR4 数据字典 https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_solar_system/ssec_dm_sso_observation.html
- 天测 https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html
- 测光 https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html
- AIP 下载说明 https://gaia.aip.de/cms/services/download/

test.log 对应最终端到端合成测试。stress.log 对应 100 批的模拟分页、分组与计数压力测试，背景配对由模拟接口返回。此后将概率积分从等间距网格改成逐条 SSO 时刻，并在一万次合成过境及端到端测试上复验。实际 TAP 服务限制、DataLink 返回格式和真实候选产额待本地联网检验。

[研究报告 v3](Gaia_DR4_Occultations_v3.pdf)
