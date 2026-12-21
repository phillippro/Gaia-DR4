Gaia DR4 flare pilot | 2026-12-19 | ESA Gaia Archive / Gaia DPAC
先读 pooled_events.csv（130 条严格事件，pooled_BH 是统一校正，BH 为批内校正）。flare_nss.csv 是 89355 颗星的匹配标签。initial_pairs_only_flag 表示是否出现在初始配对表，并不排除正式解。不要使用电子表格的浮点数读入 source_id 或 tid。
根目录为 13 星主样本，extension/ 为 12 星扩展样本。transits.csv 是宽松样本，strict.csv 是严格重拟合，ccd.csv 是配对 AF。t 单位日 BJD(TCB)−2455197.5，theta 度，w、r5、r7、rv、err 单位 mas，flux 为 G 通量，A 为目录相对增亮，仅耀斑行有意义。dt_s 在过境表表示最近目录事件时间差绝对值，在 CCD 表表示天测减测光的时差（秒）。used 为采用点数，n 为配对点数。quiet 仅表示远离目录事件，未排除其他活动。p5、p7 为绝对残差经验尾概率，nm、pm 为门控和角度匹配的样本数和尾比例。更多方法见报告第13–18页。
在可写目录解压，使用 Python 3、numpy、scipy、astropy、pandas、requests。按下列顺序在根目录运行，每行前加 python 和空格。分析从已下载文件离线复现，建议 OPENBLAS_NUM_THREADS=1。不要在原始数据目录执行网络获取脚本。
catalog.py
analyze.py
stats.py
clean.py
more.py
strictmore.py
orbital.py
strictorb.py
extended.py
ext_test.py
pooled.py
figures.py
扩展脚本使用 POSIX 符号链接，在 Linux 或 macOS 下运行。后缀 .zip 的 ESA 响应保留原始字节，实际为 VOTable XML 或 FITS，按魔数读取，不要单独解压。p 和 e 对应主样本，b 为扩展测光，bs0/4/8 对应 b.ids 每四颗的天测。stars.csv 是候选池，extra.csv 补足三个 VIM。all.csv 与 low.csv 是降序首五万和其余源；m_、sec_、s_ 是各表匹配、次分量和解类型。queries/ 仅供查阅请求逻辑，端点可能超时，使用前检查响应与截断。母表和样本均为 Gaia DR4，不可按 DR3 编号跨版本直接联结。
