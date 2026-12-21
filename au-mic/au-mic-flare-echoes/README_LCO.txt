AU Mic • 2026-12-19 • 联合测光增补（PDF 第 16–19 页）
使用 Python 3.12 及 numpy scipy pandas astropy matplotlib。在解压目录运行
python july27.py
python joint.py
后者生成 joint.csv、joint.png、profile.png、late.png。终端输出末尾 power 列依次是模型编号（1 仅 TESS，2 共享衰减）、阈值、注入系数、恢复率。参见 joint.log。
输入为压缩包内 TESS S95 FITS 和 phot.csv。原有 run.sh 复算前 15 页。地面图像未打包。
phot.csv 每行一帧，id 为 LCO archive frame ID，btjd 为 BJD_TDB−2457000，min 为相对各自 TESS 峰的分钟数。0/1/2 分别对应目标、主参考、备用参考。x,y 为从零开始的像素坐标，sat 为局部像素最大值除 MAXLIN。a,b,c 为扣天光后半径 27、34、40 像素孔径通量。frames.csv 中 t 仅供粗筛，准确时间用 btjd。南非台站的时间换算见 phot.py，夏威夷站见 times.py。相机的指向和散焦随夜变化，孔径代码只适用于所选帧。
如须从像素复算，先运行 python retry.py（约 6 GB），确认 244 个 .fz 文件齐全。保留 frames.csv 与 u.csv，将 phot.csv 改名备份后运行 python phot.py。逐帧检查参考星与坏像素后再用于发表。公开访问路径 https://archive-api.lco.global/frames/{id}/ ，签名下载链接临时生成。LCO2025A-002、LCO2025A-004。This work makes use of observations from the Las Cumbres Observatory global telescope network.
matches.csv 为 match.py 按 S95 候选峰检索的命中帧数，非完整档案普查。archive.py 包含 HST 与 MAST 查询，hst_times.csv 和 nir_times.csv 是原始检索结果的列子集，含重复产品，曝光需去重。HST 空间查询中心 311.2897, −31.3409，半径 0.03 度。LCO 数据说明 https://lco.global/documentation/data/
模型条件：地面误差是工作权重。U 照明同时使用两机，衰减拟合仅使用 fa01。注入测试固定照明代理，三千组中一半校准、一半验证，各档复用相同噪声。不可把结果解释为盘质量或反照率上限。
