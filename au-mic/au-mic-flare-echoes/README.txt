AU Mic | TIC 441420236 | TESS SPOC | 2026-12-19
阅读 PDF 第 12 页。原始 MAST FITS 可直接使用。下载地址和独立 SHA256 校验值见 sources.txt。建议复制到空白工作目录后用 bash run.sh 离线重算。参考环境见 requirements.txt。脚本会覆盖同名结果，blind.py 采用 8 个进程并行。报告图件保存在 PNG。结果文件中的时间单位 BTJD，时间差和上升、衰减参数单位秒。所有通量比均为无量纲，小数乘 10^6 得 ppm。
flares.csv 为候选清单，amp 是两小时中位数归一化后的峰值，peak 是拟合振幅，planet 仅表示进入 33 个窗口，ED 是窗口内模型积分。scores.csv 的 event 从 0 起计，仅对 planet=True 的行按原顺序编号。phi 已包含次食权重，info 和 raw 为投影后及投影前平方范数。ppm 是假设反照率 0.3 的回声峰值。windows.npz 由 flare.py 在本地生成，请先运行该步骤。
行星试验 A 见 planet_recovery.csv 和 refit.csv，planet_blocks.csv 为补充线性近似。试验 B 见 blind_trials.csv 和 blind_scores.csv，trial 0–59 用于标定，60–119 用于检验。均固定峰检测结果。disk_series.csv 逐扇区 j 是从第一个有效点起的 300 秒网格，mask 标记可用格。disk_recovery.csv 为错位实验。mask_audit.csv 中 pre、post 单位小时，span 以 5 分钟计。disk_blocks.csv 的 tail=1 是额外扣除三组指数尾后的日块重抽。各检验的零假设不同，不应挑选最小 p 值作为证据。
复算代码保留初次分析中的固定随机种子。CSV 和日志中的浮点数可能因运行环境有微小差异。盲注入背景按样本序号叠加，未在像素级重做校正。低活动段并非独立观测新样本。
Data credit: NASA TESS, SPOC, MAST/STScI. Science references and methods are provided in the accompanying report.
