Gaia DR4 褐矮星宿主初筛  |  2026-12-18
Gaia_DR4_BD_screening.csv 包含13条core和2条outside。按星表中心值 m1 × 1047.35 < 75 筛选。论文报14例，差异未解决。放宽至0.075太阳质量得15例。nss_masses_supp 同条件无新增。论文口径不可从结果唯一倒推。
m2 均空缺。m2_lower 和 m2_upper 是考虑光比不确定性的质量区间边界，单位木星质量。不能当作点估计、硬界或行星概率。12个主样本的m1相同(0.05太阳质量)，不是单独的动力学测量。M_Jmag 为合光绝对J星等，未校正消光。轨道依solution_type匹配。坐标为度，历元2017.5。ID按文本读取。
所有结果均为文献与星表初筛。无统一成像对比度曲线，未重拟合时序、原始图像或光谱。无已知双星标记不能排除双星。部分文献仅作检索线索。
https://gea.esac.esa.int/tap-server/tap/sync
https://exoplanetarchive.ipac.caltech.edu/docs/DR4-DPACP-292-The_Exoplanet_Candidate_Catalogue.pdf#page=43
https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html
queries.adql 为合并整理后的复查查询。raw目录为分步查询结果，b为严格样本，ma为扩展样本，u为0.1太阳质量内对照。运行build.py时将raw中的文件去掉.csv扩展名放在脚本同目录。
在nss_resolved_pair两侧分别查询15个源，均无匹配。
