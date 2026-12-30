# TIC 119830871 北半球候选台址

将 [RV 复算](../rv/) 中的 draws.csv.gz 传给本目录的脚本。

```bash
OPENBLAS_NUM_THREADS=1 python visibility.py /path/to/draws.csv.gz
```

[逐夜预报](windows.csv)覆盖 2027–2028 年的 69 次合相，表内仅列至少有一条轨道能完整覆盖的窗口。使用上轮 30,000 条天测与 RV 样本及 TESS 五像素点透镜权重。目标固定 ICRS 坐标 333.679991°、+40.083388°。太阳几何高度不超过 −15°，目标几何高度至少 30°，窗口向内取整到分钟。窗口两侧各扣除 30 分钟基线，边界转为 BJD TDB，再判断整个脉冲能否落入。时间列为 UTC、北京时间 UTC+8 及台址当地民用时间。远期地球自转、闰秒与当地时制需在执行前核查。

p_full 的分母含不穿盘轨道。p_full_given_cross 仅以穿盘为条件。p_full_noTESS 和 p_full_no56 分别采用不含 TESS 及去除扇区 56 的权重。月距、月高和目标高度均取窗口中点，不参与筛选。[台址配对](pairs.csv)取所有台址中 p_full 最高的 20 个窗口，枚举不同台址的组合。p_either 和 p_both 分别为至少一晚完整及两晚均完整的后验比例，使用同一轨道抽样，未假定各晚独立。same_cycle 表示是否为同一次合相。未模拟天气、遮挡、转台中断、设备可用率或测光检出率。

台址来源为 [TRAPPIST-N 官方十进制度坐标](https://ouca.uca.ma/trappist/index.php)、[SPECULOOS-N Artemis 表 1](https://orbi.uliege.be/bitstream/2268/297140/1/2209.09112.pdf) 与 [OAN-SPM 台区坐标](https://www.astrossp.unam.mx/en/visitors/faq-s-visitors)。墨西哥台址采用天文台中心作近似。TRAPPIST-N 网页的十进制经度与度分秒换算差约 0.008°，对排班影响约 2 秒。
