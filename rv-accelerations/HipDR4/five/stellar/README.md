# 五颗星的恒星参数、邻源和伴星测光检查

数据快照为 2026 年 12 月 23 日。工作目录为本目录，需 NumPy、SciPy、pandas、Astropy 和 requests。

```bash
python cmd.py
python lprime.py --no-bhac
```

第一项离线复算颜色星等检验，第二项离线复算 HIP 70253 的经验质量和固定背景轨迹。脚本会写入本目录，建议在副本中运行。第二项省略演化模型行。用 `python lprime.py` 下载并核验约 100 kB 的 BHAC15 表后可复算完整表，也可通过 `--track` 指定本地 BHAC15_iso.CIT2。运行 `python check_catalogues.py --cache /path/to/cache` 可联网更新外部交叉表，首次运行请指定一个新的外部目录。VizieR 或 ESA 服务超时时请保留已下载缓存重试。重新查询可能得到更新的星表。

## 交叉核查

[xref.csv](xref.csv) 按 DR4 加速度解中的自行，将坐标线性传播到 2000.0 并查找 8″ 内的 [Hipparcos I/239](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/239/hip_main)、[TIC 8.2](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=IV/39/tic82)、[2MASS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/246/out) 和 [Gaia DR3 AP](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/paramp)。逐项检查 HIP 编号、2MASS 标识和位置。Gaia 查询经 [ESA TAP](https://gea.esac.esa.int/tap-server/tap) 取得 DR3 与 DR4 主表、DR3 astrophysical_parameters、DR4 all_source_rvs 和 ap_rvs。历次发布的 Gaia 编号需逐源复核，本样本五颗星在匹配位置上恰好同号。TIC 和 2MASS 的双下划线 r 列为角距，单位为角秒。SIMBAD 整表查询未成功，不据此推断文献空缺。

[neighbours.csv](neighbours.csv) 记录 Gaia 于参考历元 120″ 范围内的其他源数、具备视差和两分量自行的数量，以及其中与 DR4 加速度解视差差值小于 5 mas、自行矢量差小于 15 mas/yr 的数量。两个版本中五个目标均无满足该宽松条件的邻源。更近的未分辨伴星、无完整天测的源和暗源仍可能存在。HIP 62350 在 DR3 有重复源标记。HIP 72933 的 DR3 DSC 双星分类分值达 0.999999，DR4 共 35 次 RV 中有 6 次经过解混。五个目标的 DR4 双线比例均为零。[Gaia DR3 说明](https://gea.esac.esa.int/archive/documentation/GDR3/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_dsc.html) 提醒双星类别性能较差，不能用分类分值取代轨道似然。

## 近等质量双星检验

[cmd.csv](cmd.csv) 采用上级项目所附 [Pecaut 与 Mamajek 序列](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt)，在 G、BP、RP 分别相加两个分量的通量。两种假设均对 `log M₁` 取 0.55–1.61 太阳质量之间的均匀先验，双星模型对质量比 q 取 0.8–1 均匀先验。对绝对 G 星等和 BP−RP 采用独立高斯散布，基准 0.20 和 0.045 mag，宽松 0.35 和 0.08 mag。默认使用 hosts.csv 的消光校正，raw 模式对应未消光校正，spectral 另加入 G 通量加权温度与 TIC 光谱温度的比较，并在正式误差上按平方和加 125 K。积分网格加倍后各对数证据比变化小于 0.002。HIP 46754 的原 Hipparcos B−V 缺失，本次所有目标均不以 B−V 计分。

`ln_Bpair_single` 表示在上述条件下近等质量双星相对单星光的对数证据比，负值支持单星光。[cmd_ratio.csv](cmd_ratio.csv) 给出质量比固定后的结果。太阳附近主序经验关系没有显式拟合年龄或金属丰度，质量代理和温度与原分析不独立。这些数据供敏感性检验，不宜重复计入已使用相同信息的轨道证据。HIP 89558 的排除力度最弱。HIP 70253 偏贫金属，绝对度量对序列选择敏感。

## HIP 70253 的 L′ 点源

[lprime_mass.csv](lprime_mass.csv) 给出 200,000 次条件抽样。采用 2022-02-12 NIRC2 测量的 ΔL′=5.233±0.4 mag、ρ=747.67±30 mas、PA=174.72°，以及 2MASS 合光 Ks=6.644±0.016 mag。假定点源在目标距离、无显著差异消光、为单颗场矮星。主星 Ks−L′ 取 0.03±0.08 mag，次星取 0.42±0.15 mag，参考 [Leggett 等 2002 表 6](https://arxiv.org/abs/astro-ph/0108435) 的 M4–M7 颜色。该散布也近似覆盖通带差异。通过 ΔKs=ΔL′+(Ks−L′)₂−(Ks−L′)₁ 估算亮度差、分离合光。没有实测 ΔKs。

用 [Mann 等 2019 表 6](https://doi.org/10.3847/1538-4357/aaf3bc) 不含金属项的五次式，在 4 < M_Ks < 11 取值，加 3% 相对散布。经验质量中值 0.110 太阳质量，16–84 百分位 0.096–0.130。将 M_Ks 额外改变 ±0.25 mag，测试颜色、滤镜和贫金属系统误差，并非经标定的金属丰度校正。[BHAC15](https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/) 直接按 Johnson–Glass L′ 的 Mll 插值，1–10 Gyr 太阳组成模型给出约 0.108 太阳质量。两种计算共享光度假设，未计入所有模型误差。这些估计只有在点源与主星物理关联且有上述大气性质时才成立。

[stationary_background.csv](stationary_background.csv) 用主星自行和地球质心位置计算固定远背景源相对主星的预期方位，忽略轨道和高阶运动。Gaia 主表按参考历元的质心方向计算。该假设预报 1999 年 2MASS 角距 6.03″、2016.0 与 2017.5 年 Gaia 角距 1.36″ 与 0.99″。无对应的独立目录源，亮星附近完备性未知。2027 年 2 月预测角距 1.98″、PA 141.4°，可据此检验共同自行。
