# Gaia DR4 轨道筛选及合相符号复核

本模块从 ESA 与 GAMS 的 TAP 服务提取数据，生成轨道和误差表。它不执行光变搜索。用 Python 3.12、numpy、pandas、scipy、astropy 和 requests 复算。以下命令中 `--pilot` 指向本仓库 `self-lensing/data` 的实际路径，省略该选项即可跳过逐次 RV 检查。

```bash
python nss.py --cache cache_nss --out derived_nss --pilot ../data
python nss.py --cache cache_nss --out derived_nss --pilot ../data --offline
```

首次运行需要联网。原始结果和对应 ADQL 存于缓存。可重复第一条命令恢复中断的任务。用全新缓存获取新版本，避免混用不同日期的轨道。GAMS 会更新，以下数字对应 2026-12-23 的 dr4-dev 版本。比较不同运行时应按字符串 `source_id` 关联，不依赖表的行序。

## 样本分层

| 文件 | 样本及用途 |
|---|---|
| `targets.csv` | 4,099 个主样本。4,058 个由 GAMS 筛选，41 个来自 Gaia 黑洞候选表。 |
| `secondary.csv` | 527 个边缘朝向的联合天测与单线光谱解。允许存在发光伴星，用于检验主样本的漏选。 |
| `secondary_fluxes.csv` | 补充样本的 G 波段伴星与主星通量比及上下界。183 个系统的下界已超过 0.02，提示可能有明显的伴星光。 |
| `other.csv` | 3,901 个未达到主样本质量阈值的 GAMS 源，仅用于敏感性分析。 |
| `controls.csv` | 已知自透镜双星 SLB5 与 SLB6 的 NSS 轨道。SLB6 亦在补充样本，汇总时不得重复计数。 |

GAMS 共 4,237,595 行。全表筛选 `p_tr<0.01` 得 8,036 个唯一源，按源号、解类型和 bit_index 与 Gaia DR4 NSS 主表一一匹配并核对周期。这里的 p_tr 是主序近双星可解释轨道的概率指标，与是否穿盘无关。要求通过 `q_nss41_orbit_cuts`、无 `m1_flag_m` 且 `fraction_outside<=0.5` 后保留 4,072 个。去掉 3 个无倾角误差的近正面解，11 个与黑洞候选表重合的源由黑洞表处理。没有对 GAMS 施加 2 kpc 或 2,000 天截断。

Gaia DR4 的 `bh_two_body_orbit` 共 126 个源。排除等级 3 的 71 个源，等级 1 与 2 分别有 26 与 29 个。要求给出两颗星的质量与轨道倾角后保留 26 与 15 个。黑洞表中的全部源均从 GAMS 支路剔除，避免重复和重新引入被否决的解。优先使用专门的黑洞轨道及其自身的相关矩阵。宽松组有一个解的相关系数绝对值大于 1，源号 2200441629855480576，已从该组剔除。

补充样本独立筛选 `AstroSpectroSB1`。要求周期 5 至 1,200 天、倾角 87° 至 93°、倾角误差小于 3°、显著度大于 10、gof 小于 5、视差信噪比大于 10。主表 7,815 个中，7,810 个与 GAMS 中 G<14.5 的解对应，另 5 个均更暗。补遗表 140 个中，136 个可与 `nss_masses_supp` 和 `gaia_source` 匹配。再要求 G<13.5、倾角距 90° 不超过 1.5°、主星半径小于 2.5 个太阳半径、伴星质量至少 0.30 个太阳质量、周期小于 200 天。得到主表 511 个和补遗表 18 个。去除与主样本重叠的 2 个后剩下 509+18 个。所有入选星的五维相关矩阵均通过正定性检验。

## 物理量和误差

- `m1,m2,r1` 以太阳单位表示。GAMS 暗伴星假设下取 m2 = m1 × q_min。黑洞专表采用发布质量。补充样本用 K1、周期、偏心率、倾角和主星质量反解单线光谱质量函数。半径由 R1² = M1 × 10^(4.438 − log g) 得到，GAMS 使用 GSP-Phot，黑洞与补遗使用 Gaia 源表。若缺少 log g，主样本以 M1^0.8 作粗略替代。半径、大气参数、质量和第三光的不确定性均需在逐源精查时重新评估。
- `kind` 表示质量区间或黑洞表来源。WD 为 [0.2,1.2)，WD/NS 为 [1.2,1.44)，NS 为 [1.44,2.5]，massive 为大于 2.5。仅凭这些质量区间不能证明伴星致密。对联立解，`fluxratio` 为 G 波段 F2/F1，负估计值可能来自测量误差和模型系统差异。
- `P,e,i,w,tp` 依次为周期、偏心率、倾角、主星近星点幅角和近星点时刻。角度以度表示。周期以 TDB 日表示，tp 为 BJD TDB 减 2457000，转换起点为 J2017.5 的 JD 2457936.875 TCB。s 前缀为标准差。按 ESA 的解类型参数顺序还原原始相关矩阵，再依照上述五个量重新排序。`corr_0` 到 `corr_9` 是严格下三角逐行展开。圆轨道把 e 与 w 固定为零。相关高斯只能近似轨道后验，尤其需要留意近圆轨道的 w 和 tp 的退化。
- `rv=1` 表示联合天测与光谱解可取主星远离观测者时为升交点。仅天测的轨道需保留相差 180° 的两个节点。主星位于后方时，近侧穿盘近似满足 f + w = 90°。以文献 K 与系统速度检验 NSS 轨道，SLB5 的 40 次 RV 残差标准差为 0.943 km/s，翻转节点后为 29.129 km/s。SLB6 的 31 次分别为 0.669 与 69.633 km/s。采用正确节点，NSS 名义合相比文献联合拟合分别早 15.78 和 1.11 小时。两者均有 GAMS p_tr = 1，主样本会漏掉这类系统。

## 数据与引用

- [ESA/Gaia/DPAC 数据许可与致谢](https://www.cosmos.esa.int/web/gaia-users/license)，[NSS 轨道字段和协方差参数顺序](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)，[质量和通量比](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html)。
- 本研究使用 [GAMS dr4-dev](https://gams-triage.org/) 网站的 TAP 服务。参见 [Shahaf 等 2026](https://arxiv.org/abs/2612.15890) 与 [GAMS 引用说明](https://gams-triage.org/cite/)。
- 已知系统的合相时间和速度参数采用 [Kawahara 等 2026](https://arxiv.org/abs/2612.16695) 的联合拟合，详细来源见先导项目数据说明。
