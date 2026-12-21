# Gaia DR4 × HST / JWST | 2026-12-19
按文本读取 source_id、other_id（19 位整数，勿以 Excel 默认浮点数导入）。CSV 使用 UTF-8。全部统计为元数据筛选，未检验 FITS 有效像素、饱和、混叠、参考星数量和实际检出率。

## 入口
- Gaia_HST_JWST_priority.csv 共 71 个 Gaia 源、78 条筛选记录。每个任务选一幅代表记录，target_name 为观测指向名称，未必是匹配星。h、j 对应 HST、JWST。详细观测清单通过 source_id 和 obs_id 关联。
- Gaia_HST_JWST_candidates.csv 共 3888 个源。h_n_obs/j_n_obs 计不同产品观测 ID，n_days 是不同 MJD 整数日，span_days 是档案首末记录跨度。t_min、t0、t1 为 MJD，t_exptime 为秒，em_min/max 为米，ra/dec 为度，视差 mas，自行 mas/年，加速度 mas/年²。
- targets.csv 6042 个足迹内源。A、M 分别表示两张 Gaia 表成员，同源优先展示多轨道表有光心轨道的解。acceleration.csv 与 multiple.csv 保留原解，也含边界外 1″ 内的复核对象。observations.csv 为去重后长表，edge_arcsec 负值只供边缘复核，ok 为常规联合候选。diagnostics.csv 为优先源中有加速度表记录的子集，rv.csv 是主表速度。名称和 ID 以档案为准。
## 导出及匹配
ESA Gaia TAP 中 gaiadr4.nss_acceleration_astro 全表 3365947 条（3365820 JerkColour、127 条 VIMA），gaiadr4.nss_multiple_orbits 16681 条、16535 个源，重叠 2804 个源。缺坐标从 gaia_source、all_source_astrometry 补齐。未纳入独立的 supp、两体解及已分辨双星表作为母样本。读取 ESA HST、JWST TAP 的 ivoa.obscore，dataproduct_type=image、calib_level 1/2，共 3457812 行，24 条 JWST 一级记录缺有效几何字段，其余均分批做球面匹配。J2017.5 坐标按线性自行传播到 t_min，三维单位向量粗筛后在局部切平面检验多边形，缺自行者用原位置仅做覆盖；忽略视差、弯曲和光心波段差。重复产品按任务、ID、目标和时刻去重，优先二级。档案不同版本与同源多解可能导致边缘差异。
常规样本要求有自行、二级成像、有效曝光时间、离边界至少 1″。HST 取 ACS/WFC、HRC、WFC3/IR、UVIS、WFPC2/PC、WFC、NICMOS 1–3，排除 hst_ 合并产品。JWST 限 NRC_IMAGE、MIR_IMAGE、NIS_IMAGE。JWST 及 MJD≥60500 的 HST 以档案 release 日期不晚于 2026-12-19 筛选，更早 HST 默认可用。未核查每个文件访问权限。曝光足迹可能跨空隙。不要将产品记录数当作独立历元。
## 分辨优先级
1_pair 为 4 个已知星对（5 个源）。pairs.csv 取 nss_resolved_pair 两端交叉检索，用 Gaia 主表两端的坐标和自行估算历史角距。both_inside 要求目标到边界大于估算间距加 1″。pass 要求间距至少 2 倍估算 PSF 宽度、G 亮差≤4、主星视差信噪比≥5、两星视差差异在合并 3σ（加 0.1 mas 底噪）内，切向相对速度低于投影距离处 3 太阳质量逃逸速度。strong 再要求至少两条记录，J2017.5 间距≤3″、质量尺度 Mmin<2 太阳质量。最终 1_pair 加速度与邻星方位差≤15°，5_misaligned 超过此角度。4_control 其余通过 pass 的对照。轨道弯曲可使历史间距线性外推失效。Mmin=a ρ²/(4π²ϖ³) 仅在加速度可视为瞬时主星加速度时有下界意义；此处只做相容性检查。
2_acceleration 是 24 个检索窗口。acc_search.csv 用正加速度模、视差信噪比≥10、NSS significance≥5（在 JerkColour 中是 jerk，在多轨道中按其模型定义）、至少两条观测、10≤G≤18.5，排除本次已匹配 Gaia resolved_pair 的对象。rho_face_003=√(4π²×0.03×ϖ³/a)，为假定 0.03 太阳质量暗伴星、分离矢量在天球面的角距尺度。选取尺度≥2 倍 PSF 的目标。它是有利投影下的上限，不是预计间距、质量或检出概率，也不能据此认定存在新伴星。LTT 1445 A 有已知 BC 伴星。perspective_scale 仅按主表径向速度计算透视加速度模（mas/年²），不能直接重复扣除。
3_orbit_saturation 采用 Thiele–Innes、历元和周期传播光心，按总质量 1 太阳质量用开普勒定律换算相对轨道（另列 0.3、2 太阳质量）。要求模型角距≥1 倍 PSF、半长轴信噪比>3、视差信噪比≥5、仅周期误差引起的相位漂移<0.1 周且光心轨道小于相对轨道。IRAS 21500+5903 的 MIRI 有已知饱和风险，见 arXiv:2512.15477，优先查掩膜。所有角距、fwhm 为 mas；ratio 是不同组中所用角距尺度与仪器估计 FWHM 比，不能跨组直接排序。HST 用仪器典型值，JWST 用近似 33 mas/微米和仪器下限，细节见 rank.py。非检出需做二维间距和亮差的注入恢复。
## 复现
code 内 Python 需要 numpy/scipy/pandas/shapely>=2/requests。按 run.py a 5、run.py m 1、run.py h 4、run.py j 3、raw.py h 4、raw.py j 4、extraquery.py、missing.py、release.py、geom.py、batch.py、enrich.py、components.py、audit.py、catalog.py、rank.py、meta.py、more.py、package.py 顺序用 python 执行。TAP 可能超时，重试失败分块，核对 progress.py、count.py 和 audit.py；完整输入需数 GB。汇总核对见 counts.txt。公开入口 https://gea.esac.esa.int/archive/ 与 https://hst.esac.esa.int/、https://jwst.esac.esa.int/ 。

LTT1445.csv 是主表 0.004 度内的三个源，用多表中的加速度解作 A 的自行。LTT1445_frames.csv 的 safe_both 要求 A 到曝光边界的距离大于到两颗近邻线性外推的最大间距再加 1″。满足者 HST 13 条、NIRCam 3 条。未考虑 BC 轨道弯曲；不满足者不一定被排除。A 与 BC 的命名参见 Winters 等 (2022), AJ。重新运行 ltt.py 需把 LTT1445.csv 保存在 result 中。
