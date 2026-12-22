# Gaia DR4 NSS 与 OpenOrbit 轨道对照

[网页截图](orbit_preview.png) · [中文使用手册第 17–20 页](Gaia_DR4_Faint_Epoch_CN.pdf) · [逐源 CSV](orbit_comparison_197.csv) · [分组统计](orbit_metrics.csv) · [改动拟合设置后的结果](sensitivity_801032.csv) · [两个疑难源](orbit_cases.json)

## 学生使用方法

按[连接步骤](QUERY.md)用查询口令登录。输入完整 DR4 编号，或在坐标搜索结果中点选源。服务按十进制 `source_id` 精确匹配，坐标只用来选择目标。查询页同时显示两份星表的周期。选“在线分析 ↓”和“运行分析”，再点“星表对照 ↓”。

[![轨道与星表对照的实测界面](orbit_preview.png)](orbit_preview.png)

1. 先清空轨道初值，按默认设置自动多峰搜索。拟合完成后才计算差值，星表不会参与选峰。展开“星表误差、其他解与差值定义”，查看星表形式误差、其他解和两表间的差异。
2. 大字为本次解。每行右侧显示本次拟合减去星表值的差。周期和光心角半长轴再除以相应星表值，用百分数表示。偏心率为无量纲差，倾角用度，保留 0–180°，不折叠为锐角。节点的 180° 歧义不适用于倾角。
3. 橙色表示绝对差超过本次复查阈值，依次为周期 5%、偏心率 0.10、光心半长轴 10%、倾角 5°。这是方便初筛的经验选择，未作显著性标定。即使全在阈值内，也要检查观测跨度、质量标志、过境残差和留出预测。
4. 先保存“对照 CSV”和“完整结果 JSON”。“扩大至 5,000 天并重拟”保留其他权重设置，清空初值并重新搜索。点“填入 NSS 周期”或“填入 OpenOrbit 周期”后，再点“运行分析”可检查局部解。手填初值的结果不参加盲搜索统计。超过 5,000 天的轨道请离线分析。
5. CSV 每份星表一行，包含配置、星表值、形式误差、拟合值和带符号差值。按文本或 int64 读取编号。JSON 的 `catalogs` 字段还包含另列解、主表或补充表标记、OpenOrbit 标志和两表间的差值。网页不会保存历史结果。

**状态判读**　“未收录”表示在已覆盖的 OpenOrbit v2.4 编号段中没有这一行。“无可比天测主解”也可能有单独光谱解等其他记录。“多个主解”时不自动挑选。未缓存或缓存异常时不会推断源缺失。网页只查询本地星表，监控口令无查询权限。

## 管理员升级

将新版全包解压到单独目录，保留原下载任务。以下命令在解压后的 Gaia_DR4_Faint 或仓库的 epoch-astrometry-mirror 目录运行，把 ROOT 换成原镜像根目录。重启网页即可使用，无需重建历元索引。

```bash
export ROOT=/data/gaia_dr4_mirror
bash run_sjtu.sh --offline
bash run_sjtu.sh --web --query
```

[801032 区星表快照](pilot_801032/orbits_801032.json)已打包。在线试跑仍需该区的历元索引和原片。其他天区由管理员在另一个终端执行下列命令。传输节点需要能够访问 ESA TAP 和 Caltech Box。该步骤只读原索引、写入星表缓存，不调用 Globus。

```bash
export ROOT=/data/gaia_dr4_mirror
# 用一个已建索引的天区实测。可在 --region 后列出多个分区编码
bash run_sjtu.sh --catalog --root "$ROOT" --region 801032

# 顺序同步当前所有已建索引的天区。重复执行会跳过已覆盖的分区
bash run_sjtu.sh --catalog --root "$ROOT" --all-indexed

# 明确重新获取一个分区
bash run_sjtu.sh --catalog --root "$ROOT" --region 801032 --refresh
```

星表缓存写在 `$ROOT/catalogs/orbits_天区编码.json`。星表下载按分区顺序推进，网络失败后重跑同一命令即可。新分区完成索引后再次运行 `--all-indexed`。旧快照有效时维持旧结果，两个来源读取成功后才原子替换，重新查询生效。请在同一账号下运行网页和同步程序。手动指定 `--openorbit /path/OpenOrbit_v2.4.fits` 可使用已下载的完整 FITS，程序校验发布文件 SHA-256，仍需 ESA TAP。全镜像装载时宜使用完整本地 FITS，避免反复远程定位。

## 数据和选择

- 2026-12-22 的本地镜像试区 801032。冻结[上版拟合结果](validation_801032.csv)中主表天测解来源为 `nss_two_body_orbit` 的 197 个不同编号，保留全部 16,346 条原始过境对应的源。另 19 个暗星样例不参与本表。没有附加 G 星等限制。
- 用 [ESA TAP](https://gea.esac.esa.int/tap-server/tap) 查询 `gaiadr4.nss_two_body_orbit` 和 `gaiadr4.nss_two_body_orbit_supp`。整个索引编号范围有 273 条主表记录、0 条补充记录。197 源中有 155 个 Orbital、27 个 OrbitalPoorlyConstrained、15 个 AstroSpectroSB1。另列 12 条 OrbitalAlternative 和 10 条 SB1。程序优先采用唯一可比的补充表天测轨道，同层主解不唯一时保留歧义。只比较有光心半长轴的 Orbital、OrbitalPoorlyConstrained、AstroSpectroSB1/SB2。VIMO 的半长轴含义不同，排除。
- [OpenOrbit v2.4](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3) 原表有 4,141,690 行。程序验证 FITS 表头指纹，在有序的 64 位编号上二分定位，校验 HTTP 范围、两端覆盖和行序。试区取零起始行区间 [2387338, 2389386)，其中有 169 条记录位于本地编号范围内，150 条精确命中 197 源，139 条 flag_bits = 0，11 条有标志。另 47 个编号未收录，其中 23 个为 NSS 约束不足解。本次仅读取相关字节区间，未对远程整表重算 SHA-256。另一个重叠范围读取及 ESA 全列查询对照了相同编号段的轨道字段。快照记录 TAP 查询、响应校验值与 FITS 字节块校验值。
- 采用 NSS 的 period、eccentricity、semi_major_axis、inclination 和 OpenOrbit 的 period_days、eccentricity、a0_mas、inclination_deg。光心半长轴单位为 mas。对照同一 DR4 历元数据的不同处理结果，无法据此估计绝对准确度、发现率、纯度或质量精度。参考 [ESA 数据模型](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)、[El-Badry 等 2026](https://arxiv.org/abs/2612.30798) 和[数据致谢](README.md)。

## 轨道一致性

表中为逐源绝对差的中位数。四项通过指上述四个阈值同时满足。最后一行直接比较两份星表，以 NSS 为分母。共同样本消除了匹配范围不同的影响，仍保留同源观测相关性。

| 拟合与参考 | N | 周期 ≤5% | 四项通过 | 周期 | 偏心率 | 光心半长轴 | 倾角 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 默认 / NSS 全部 | 197 | 148 | 113 | 0.586% | 0.0388 | 2.880% | 1.603° |
| 默认 / NSS 共同样本 | 150 | 123 | 98 | 0.438% | 0.0275 | 2.424% | 1.140° |
| 默认 / OpenOrbit | 150 | 132 | 124 | 0.225% | 0.0176 | 1.024% | 0.610° |
| OpenOrbit / NSS | 150 | 134 | 120 | 0.260% | 0.0158 | 1.541% | 0.897° |

两张星表共同的 150 个源中，默认周期同时与两表相差不超过 5% 的有 121 个，只与 OpenOrbit 吻合 11 个，只与 NSS 吻合 2 个，两边都超限 16 个。NSS 全部与 OpenOrbit 的四项绝对差第 90 百分位分别是 (22.86%, 0.171, 23.12%, 6.63°) 与 (6.00%, 0.083, 8.29%, 2.80°)。只看中位数会低估长尾。

![四个参数随观测覆盖的偏差](orbit_precision.png)

横轴用有效过境跨度除以各自星表周期。灰色区覆盖不到两个周期。红虚线为各面板复查阈值。绘图仅使用默认未指定初值的结果。

### 不一致的来源

1. **覆盖与搜索边界。** NSS 的 49 个周期差超过 5% 的源中，48 个覆盖不足两个参考周期，33 个碰到本次搜索边界，27 个 NSS 周期超过 2,000 天。OpenOrbit 的 18 个中有 18 个不足两周期，17 个参考周期超过上限。各项会重叠。覆盖至少两个周期时分别有 84/85 和 76/76 在 5% 以内。只用 NSS 约束不足解时仅 9/27 在 5% 以内。
2. **改变上限。** 保持同一批过境和权重，把上限放宽到 5,000 天并重新生成频率网格、自动多峰搜索。NSS 由 148/197 提升至 155/197，9 个转好、2 个转差。OpenOrbit 由 132/150 提升至 141/150。30 个 NSS 周期超过 2,000 天的源，周期绝对相对差中位数由 29.74% 降到 8.59%。改为不降权、仍搜 20–2,000 天时，两表的 5% 通过名单均不变。
3. **周期和轨道形状可分离。** `4655675936766730624` 的 P = 1177.36 天，NSS 1180.75 天，OpenOrbit 1175.27 天。本次 e = 0.95 触顶，光心半长轴 0.484 mas，两表均约 0.195 mas。固定各表 P 和 e，在本地权重下重拟参考相位和九个线性参数，χ² 相对自由解仅增加 0.64 和 0.50。说明在采用的简化权重下，偏心率、投影几何与振幅存在退化。该源 OpenOrbit flag_bits = 32。
4. **竞争峰。** `4656012937078289280` 的自动解为 49.975 天，NSS 85.164 天，OpenOrbit 未收录。用 NSS 初值局部搜索得 85.980 天，χ² 只比自动解大 0.135。两个解的偏心率都触顶，自动解 ΔBIC = −27.46。需重估噪声和扫描相关性，现有结果不能选定周期。
5. **星表自身分歧。** `4656099592338572160` 的自动解 1606.68 天，OpenOrbit 1604.98 天，NSS 1504.18 天。不能由两对一判定哪一个正确。应检查历元选择、误差模型和 RV 数据。混合天测和光谱的解还可能含有额外约束。

## 可复现检查

运行前激活与下载器相同的环境。首组仅需随包文件。表中 base 为原 20–2,000 天 Huber 解，wide 为 20–5,000 天，plain 为原范围不降权。分组统计另给出有符号中位差、绝对差中位数、68% 和 90% 分位数。两表差值的字段以 oo_nss 开头。读取 CSV 保留长编号精度。

```bash
source .venv-sjtu/bin/activate
work=$(mktemp -d)
python compare_orbits.py --out "$work/tables"
# 下列三条要求原 801032 区的原片和索引
python refit_sensitivity.py --root "$ROOT" --workers 2 --out "$work/refit.csv"
python compare_orbits.py --sensitivity "$work/refit.csv" --out "$work/replay"
python orbit_cases.py --root "$ROOT" > "$work/cases.json"
# 可选重绘，需安装 matplotlib
python plot_comparison.py --out "$work/precision.png"
```

[星表下载与匹配](orbit_catalog.py) · [对照统计](compare_orbits.py) · [两轮重拟](refit_sensitivity.py) · [疑难源固定参数检验](orbit_cases.py) · [图表程序](plot_comparison.py)
