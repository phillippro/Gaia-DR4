# Gaia DR4 × Euclid DR1 先导研究（2026-12-19）
建议用 Python pandas 读取，source_id、object_id 必须按字符串导入。不要用 Excel 自动转换长整数。
targets.csv 为 166 个曝光外边界内的 Gaia 源，n 和 short 为曝光数与短曝光数，span_d 为天数。matches.csv 为逐曝光记录。坐标仅含线性自行，未校正视差与轨道。外边界包含芯片空隙。
pilot20.csv 进一步要求 G>17，gof<3，有短曝光。wide_survey20_match.csv 和 wide_mode20_match.csv 是其 MER 搜索结果。deep_visits_match.csv 和 wide_mode_match.csv 针对跨度超过100日的5个目标。以平均预报位置为圆心，半径1.26角秒。sep_arcsec 仅供辨认。FLAG_VIS 非零需查图。重复记录不等同于独立探测。没有取得有效图像切片，没有实测轨道质量。
复现需要 Python、numpy、pandas、scipy、matplotlib、requests。fetch.py 从 ESA TAP 查询两份输入（已附 nearby.csv，frames.csv 需重新取），再按顺序运行 match.py、check.py、check20.py、survey20.py、summarize.py。检查 HTTP 状态和返回表头，档案偶尔超时。check.py 的 wide_survey 查询在本次超时，未纳入。counts.csv 来自 SELECT solution_type,count(*) AS n FROM gaiadr4.nss_acceleration_astro GROUP BY solution_type。
分别运行 pilot.py、two.py、stress.py。每周期400组方向及噪声，每周期共享一个模拟扫描序列，55个沿扫描点，0.35 mas 白噪声，模拟视差因子。主星0.25太阳质量，暗伴星30木星质量，视差15 mas。每坐标误差见第二列（0表示无后续位置）。对6到100年501个周期逐一解线性位置、自行、视差、圆轨道投影，最大奇异值转半长轴，根据质量函数反解质量。joint_hit 为周期相对误差低于20%且质量相对误差低于30%的比例。tight_profile 为 Δχ²≤3.84 周期包络不碰边且上下限之比小于2的比例，不保证覆盖率。ecc1/2 是 e=0.4 注入而用圆轨道回收的偏差测试。无实际扫描律或样本选择，不可外推发现数量。
