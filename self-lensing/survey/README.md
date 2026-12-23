# Gaia DR4 NSS × OpenOrbit 双星自透镜搜索

[中文报告](../study.pdf) · [系统计数](results/counts.csv) · [唯一源表](results/catalogue.csv) · [逐轨道筛选表](results/vetting.csv) · [中英文项目页](../README.md)

## 数据边界

2026-12-23 冻结。主样本由 4,099 个 NSS 暗伴星候选、527 个近侧向 AstroSpectroSB1 补充目标和 5,137 组 OpenOrbit 解组成，交集 3,956 个。两表共享 Gaia 观测。以 NSS、补充样本、OpenOrbit 为顺序选择每个源的首选解，所有可见增亮的备选解分别检验。质量分组为暗伴星假设下的筛选标签。WD/NS 覆盖 1.20 至 1.44 太阳质量的过渡区。大质量组保留未进入专门 BH 清单的高质量解。筛选条件和上游复算见 [NSS](NSS.md) 与 [OpenOrbit](OPENORBIT.md)。并非对所有 NSS 解做了逐星测光。

| 文件 | 口径 |
|---|---|
| [geometry.csv](results/geometry.csv) | 9,763 条星表轨道。p_cross 为穿盘比例，p_plus 另要求预测净增亮。tc16/50/84 是参考历元附近主节点分支的条件分位数，单位 BTJD。 |
| [catalogue.csv](results/catalogue.csv) | 5,807 个唯一源。轨道数值取首选解，has_ 开头的列对全部解取并集。空值表示未进入相应流程。 |
| [search.csv](results/search.csv) | 1,478 组可能增亮的星表解，另含 SLB5 外部轨道和两条已知星历对照。p_g、p_t、p_any 以有效轨道数为分母，计入正脉冲且中心采样命中。 |
| [vetting.csv](results/vetting.csv) | 排除三条外部测试记录后计算重复性、反号、振幅和亮伴星警告。用 source_id 去重。inspect 为通过筛选、需人工复查的标记。 |
| [by_mission.csv](results/by_mission.csv) | 双任务均有时序的子样本，剔除 SLB6 和备选解。G、T、GT 分别为仅 Gaia、仅 TESS 和两者联合。对同一组轨道做三轮试验。 |
| [控制组](results/control_events.csv) / [孔径](results/apertures.csv) / [错位](results/fixed_phase.csv) | 控制组与两颗已有报告的候选单独使用公开星历。不同孔径复用相同曝光。 |
| [逐 CCD 检查](results/fixed_af.csv) / [同时曝光](results/overlap.csv) / [孤立点](results/single_visit.csv) | BTJD 为 BJD_TDB − 2457000。AF 按过境合并。孤立点的 p_fixed 是固定位置下有限过境序列的经验秩。 |

保留 source_id、transit_id 为字符串或有符号 64 位整数。用电子表格打开时应将这两列指定为文本。输入目录含 [轨道表](inputs/)、[TESS 清单](inputs/tess_manifest.csv)、[逐 CCD 目标](inputs/ccd_ids.csv) 和 [时序文件校验表](inputs/snapshot.csv)。

## 复算

在仓库的 self-lensing/survey 目录执行。Python 3.12 下验证。仅检查星表、正对照和统计口径时，无须下载光变。

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python verify.py --tables-only
python screen.py
```

完整离线复算使用随中文报告提供的 Gaia_DR4_SelfLens_Data.zip。压缩包里有 1,162 份 Gaia 目标文件、991 份 TESS 时序、8 份孔径和 QLP 光变与 5 份未合并的提取时序。解压后目录应直接位于 survey 中。代码仓库只存清单、上游脚本、少量复核输入和全部结果。

```bash
unzip /path/to/Gaia_DR4_SelfLens_Data.zip
python verify.py
NWORK=4 python search.py
python summarize.py
python independent.py
python control_fold.py raw_subset --out results/control_events.csv
python followup.py apertures
python check_phase.py apertures
python gaia_folds.py
python overlap.py apertures
python event_check.py raw_subset --out results
python single_visit.py . --output results/single_visit.csv
python rv_check.py
python verify.py
```

命令会重写相应结果表。search.py 按源缓存到 runs/，可在中断后继续。改变输入或代码时建议移走旧 runs/。只复核一个目标可运行 `python search.py 5583084926455785728`，该命令只更新逐源缓存。原始全样本保留 1,481 行，summarize.py 会检查星表边界。用全新目录重做时须保留父目录 data/ 下的先导样本和固定星历。

## 重新请求观测

下列命令从在线服务复取核心时序。上游版本、过境标记或数据产品可能变化。若要精确重放报告，使用已校验的离线包。网络下载器可断点继续。若 Gaia@AIP 暂不可用，见 [镜像与格式核验](CCD_MIRRORS.md)。

```bash
python aip_ccd.py inputs/ccd_ids.csv --root aip
python as_npz.py aip/*.vot --correction inputs/AdditionalErrorsGccd.csv --out phot
python tess_fetch.py inputs/tess_manifest.csv --out fetch
cp inputs/1957170078000152064.csv.gz fetch/lightcurves/
python prepare.py fetch/lightcurves
mkdir -p apertures
(cd apertures && python ../alternate_apertures.py && python ../second_apertures.py && python ../qlp_alt.py)
```

控制检验和 event_check.py 可将 raw_subset 替换为 fetch/lightcurves。TESS 产品由 TESSCut 五像素、QLP SAP、SPOC PDCSAP 组成，另有单独提取的 TIC 119830871。优先覆盖合相可能性高的扇区，未遍历每个源的全部可用产品。质量掩码、未合并数据的逐事件基线和质心排查见 [事件核验](event_check.md)。

## 结果解释

- 用相关轨道抽样生成合相时刻、持续时间与冲击参数。无 RV 定向时随机选择两个节点分支。不能将星表中位轨道外推到所有历元后再把时间误差独立相加。TIC 119830871 用原先 Gaia 天测与 RV 的 30,000 组样本，不带 TESS 权重。
- 小透镜近似含线性临边昏暗和白矮星遮挡。逐 AF 曝光按 4.42 秒近似积分，再按同一次过境的误差权重合并。短采样 TESS 在连续段合并到约 10 分钟，长曝光保留原宽度。投影去掉局部线性趋势和短周期双星的两个谐波。时间序列注入在同一投影下处理，固定孔径、误差和掩码。
- 对每个解在最多 128 个可观测模板上取最大分数。跨周期重复分数取全样本分数和两半分数两倍中的最小值，再对模板取最大。z_neg 是反号的最大单次匹配。z_rep≥6 时 fit_factor、z_gaia、z_tess 对应重复模板，其他情况对应总分最高模板。
- 每次打乱独立平移每个 TESS 扇区和 Gaia 过境的标准化残差，保留内部次序，重复搜索整个模板库。每个解初筛 1,999 次，高分尾部至多 199,999 次。相同分值计入超越数。p_family 将局部重复假警率乘以 1,249 个实际检验解并封顶为 1。要求 z_rep≥6、p_family≤0.01、z>z_neg、0.25≤fit_factor≤4，另排除补充样本中可见光通量比下界超过 2% 的系统。阈值属于探索性筛选，稀疏相位、相关噪声和参数选择会限制假警率解释。
- 注入选未参加模板库构造的最多 256 个可观测轨道，0、0.5、1、2 倍振幅共用残差。rec_phys 的分母是 n_inj，repeat_phys 用 n_inj_rep。分别超过局部错位 99% 分位及 5 或 6 的下限，且最佳模板与注入形状余弦相似度至少 0.5。重复通道另须注入本身覆盖至少两次合相。两项独立计分。按试验汇总的恢复率不等于全天发生率，也未施加最终人工复核。
- SLB6 在补充样本内，SLB5 仅作外部检验。使用已有 TESS 星历复核 TIC 63082902 与 TIC 52869343 时，错位检验不能抵消最初的星历选择。BH 38 的额外圆轨道 RV 试验使用全部带标记的数据，只做敏感性测试。

## 来源与致谢

[El-Badry et al. · OpenOrbit](https://arxiv.org/abs/2612.30798) · [Shahaf et al. · GAMS](https://arxiv.org/abs/2612.15890) · [Kawahara et al. · SLB5/6](https://arxiv.org/abs/2612.16695) · [D. Jimenez Alba · 两颗在先候选](https://doi.org/10.5281/zenodo.25403884) · [Agol · 大光源近似](https://doi.org/10.1086/376833) · Nauenberg 1972, ApJ 175, 417。

感谢 ESA/Gaia/DPAC、Gaia@AIP、Flatiron、NASA TESS/MAST、SPOC 和 MIT QLP。[CU5 校准来源与致谢](inputs/CU5.txt) 及 [Gaia 使用许可](https://www.cosmos.esa.int/web/gaia-users/license)。This product makes use of public data provided by ESA/Gaia/DPAC/CU5 and prepared by Saad Ahmed and Dafydd Wyn Evans.

## 重新排版报告

需要另装 WeasyPrint 和 Noto Sans CJK SC、Noto Serif CJK SC 字体。执行 `python report.py` 可生成仓库的 study.pdf，附加 `--appendix --output Gaia_DR4_SelfLens_CN.pdf` 可加入合相时刻误差附录。该脚本用于重绘 2026-12-23 冻结结果，部分文字为当次数据的人工解读。变更样本后应重新撰写解读并更新核验基准。
