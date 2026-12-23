"""Render the frozen 2026-12-23 Chinese report with WeasyPrint and Noto CJK."""

import argparse
from pathlib import Path

import pandas as pd
from weasyprint import HTML

base = Path(__file__).resolve().parent
R = base / "results"
root = "https://github.com/phillippro/Gaia-DR4/tree/main/self-lensing"
green = "#087f75"
blue = "#1b4764"
orange = "#ba5229"
style = """
@page {size:A4;margin:0}
* {box-sizing:border-box}
body {font:14.3px/1.62 "Noto Sans CJK SC",sans-serif;color:#19394c;margin:0}
section {position:relative;width:210mm;height:296.8mm;padding:15mm 17mm 14mm;break-after:page}
section:last-child {break-after:auto}
header{border-top:4px solid #117c74;padding:10px 0 20px;color:#0d7067;font:700 11.7px "DejaVu Sans";letter-spacing:1.1px}
header span,footer span {float:right}
h1 {font:700 28px/1.35 "Noto Serif CJK SC";margin:0 0 10px;color:#10354d}
h2 {font-size:17px;line-height:1.42;margin:18px 0 5px;color:#0d4156}
p{margin:5px 0 9px}
.lead {font-size:16.5px;line-height:1.6;margin-bottom:15px}
.note {font-size:12.5px;color:#476273;line-height:1.56}
aside {margin:14px 0 10px;background:#eaf5f2;border-left:3.5px solid #097d73;padding:10px 14px;line-height:1.62}
strong,b{color:#006e65}
a {text-decoration:none;color:#08675f;border-bottom:1px solid #89c3be}
table {width:100%;border-collapse:collapse;margin:9px 0;font-size:13px;line-height:1.48}
td,th{padding:6px 7px;text-align:right;border-bottom:1px solid #d4e1e5;vertical-align:middle}
tr:nth-child(even) td{background:#f3f7f8}td:first-child,th:first-child{text-align:left}
th {color:white;background:#183f55;font-weight:500}
.left td,.left th{text-align:left}
.compact td,.compact th{padding:5px;font-size:12.5px}
.stats {display:flex;justify-content:space-between;margin:14px 0 17px;border-top:1px solid #a2bdc7;border-bottom:1px solid #a2bdc7;padding:12px 3px}
.stat {color:#486375;font-size:13px}
.stat b{font:700 26px "DejaVu Sans";display:block;padding-bottom:3px}
.svg{display:block;font:12px "DejaVu Sans","Noto Sans CJK SC";fill:#2a4f62;margin:7px 0}
footer{position:absolute;bottom:10mm;left:17mm;right:17mm;border-top:1px solid #bcd0d3;padding-top:8px;font:11.4px "Noto Sans CJK SC";color:#547181}
.eq{padding:11px;font:15px "DejaVu Sans","Noto Sans CJK SC";color:#10374b;text-align:center;background:#f0f5f6;margin:10px 0}
"""


def table(header, rows, cls=""):
    return (
        f'<table class="{cls}"><thead><tr>'
        + "".join(f"<th>{k}</th>" for k in header.split("|"))
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join(f"<td>{k}</td>" for k in row) + "</tr>" for row in rows
        )
        + "</tbody></table>"
    )


def kpi(rows):
    return (
        '<div class="stats">'
        + "".join(f'<div class="stat"><b>{v}</b>{k}</div>' for v, k in rows)
        + "</div>"
    )


def svg(h, parts):
    return (
        f'<svg class="svg" width="661" height="{h}" viewBox="0 0 661 {h}" xmlns="http://www.w3.org/2000/svg">'
        + "".join(parts)
        + "</svg>"
    )


def line(x, y, j, k, c="#cedee3", w=1):
    return (
        f'<line x1="{x}" y1="{y}" x2="{j}" y2="{k}" stroke="{c}" stroke-width="{w}"/>'
    )


def txt(x, y, s, a="start", c=blue):
    return f'<text x="{x}" y="{y}" text-anchor="{a}" fill="{c}">{s}</text>'


def point(x, y, c, r=4.5):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>'


def events():
    d = pd.read_csv(R / "reported_events.csv")
    data = d[(d.ephem == "published") & (d.aperture == "ap5")]
    p = []
    for j, (sid, s) in enumerate(data.groupby("source_id")):
        x = 50 + j * 329
        c = [green, blue][j]
        p.append(
            txt(
                x,
                17,
                ["TIC 63082902    ·    9 / 9", "TIC 52869343    ·    11 / 12"][j],
                "start",
                c,
            )
        )
        for k in [-1, 0, 1, 2, 3, 4]:
            y = 154 - k * 28
            p += [
                line(
                    x,
                    y,
                    x + 277,
                    y,
                    "#7796a1" if k == 0 else "#d5e0e3",
                    1.4 if k == 0 else 0.8,
                ),
                txt(x - 6, y + 4, str(k * 1000), "end"),
            ]
        for i, row in enumerate(s.itertuples()):
            xx = x + 277 * (i + 0.5) / len(s)
            yy = 154 - row.ppm * 0.028
            e = row.sigma * 0.028
            p += [
                line(xx, yy - e, xx, yy + e, c, 1.4),
                point(xx, yy, c if row.ppm > 0 else orange),
            ]
        for sec in s.sector.unique():
            ind = [ii for ii, vv in enumerate(s.sector) if vv == sec]
            mid = x + 277 * (sum(ind) / len(ind) + 0.5) / len(s)
            p += [
                line(
                    x + 277 * min(ind) / len(s) + 2,
                    198,
                    x + 277 * (max(ind) + 1) / len(s) - 2,
                    198,
                    c,
                ),
                txt(mid, 214, str(sec), "middle"),
            ]
    return svg(222, p)


def transit():
    d = pd.read_csv(R / "fixed_af.csv").query("inside")
    p = []
    for val in [-2, -1, 0, 1, 2, 3]:
        x = 150 + val * 58 + 116
        p += [
            line(x, 6, x, 112, "#748f9b" if val == 0 else "#d3e0e4"),
            txt(x, 128, str(1000 * val), "middle"),
        ]
    for i, r in enumerate(d.itertuples()):
        y = 23 + 36 * i
        x = 266 + r.excess_ppm * 0.058
        e = r.err_ppm * 0.058
        p += [
            txt(0, y + 4, f"{r.btjd:9.4f}"),
            line(x - e, y, x + e, y, green, 2),
            point(x, y, green),
            txt(654, y + 4, f"{r.excess_ppm:+.0f} ± {r.err_ppm:.0f} ppm", "end"),
        ]
    return svg(137, p)


def bar(df):
    p = []
    for j, (k, name) in enumerate(
        [("G", "Gaia"), ("T", "TESS"), ("GT", "Gaia + TESS")]
    ):
        y = 15 + 34 * j
        p.append(txt(3, y + 4, name))
        for col, dy, c in [("recover", -5, blue), ("repeat", 6, green)]:
            n = int(df.loc[k, col])
            p.append(
                f'<rect x="108" y="{y + dy - 4}" height="8" width="{n * 0.793}" fill="{c}"/>'
            )
            p.append(txt(116 + n * 0.793, y + dy + 4, str(n)))
    return svg(101, p)


def build(full):
    pages = []

    def page(tag, title, text):
        pages.append((tag, title, text))

    v = pd.read_csv(R / "vetting.csv")
    counts = pd.read_csv(R / "counts.csv").set_index("kind")
    assert v.loc[v.inspect, "source_id"].tolist() == [4763604543604790272]
    assert v.stat_pass.sum() == 9 and v.n_inj.sum() == 147124
    cat = [
        ("BH", "黑洞名单"),
        ("NS", "中子星质量段"),
        ("WD/NS", "白矮星或中子星"),
        ("WD", "白矮星质量段"),
        ("massive", "其他大质量解"),
    ]
    counts.loc["all"] = counts.sum()
    rows = [
        [name]
        + [
            f"{int(counts.loc[k, f]):,}"
            for f in [
                "parent",
                "in_phot",
                "in_tess",
                "has_n_hit",
                "has_n_rep_temp",
                "has_inspect",
            ]
        ]
        for k, name in cat + [("all", "合计")]
    ]
    page(
        "01   /   SURVEY",
        "Gaia DR4 与 TESS 双星自透镜搜索",
        f"""
    <p class="lead">在 NSS 和 OpenOrbit 选出的 5,807 个系统中，<b>没有新增达到可靠门槛的自透镜候选体</b>。唯一通过重复性、反向信号和振幅筛选的系统，是已知的白矮星双星 SLB6。</p>
    {kpi([("5,807", "独立系统"), ("1,161", "轨道允许净增亮"), ("1,007", "有实际采样命中"), ("632", "可检验重复性")])}
    <h2>哪些源真正接受了测光检验？</h2>
    {table("首选解分组|母样本|有 Gaia|有 TESS|有命中|可重复|通过", rows)}
    <p class="note">“有 Gaia”指在本轮轨道预筛后提取了逐 CCD 测光。“有命中”要求至少一条净增亮轨道与真实采样重合。“可重复”要求模板覆盖至少两次不同合相。质量段是选样标签，尚不能确定伴星性质。</p>
    <h2>三类值得区分的信号</h2>
    <p><b>已知系统。</b> SLB6 在补充样本中直接检出。按已发表星历检验，SLB5 的 9 次、SLB6 的 43 次可用合相均出现增亮。SLB5 属于外部对照，不计入母样本。</p>
    <p><b>优先后随。</b> TIC 63082902 和 TIC 52869343 已由 Jimenez Alba 公开报告。固定其星历后，TESS 分别有 9/9 和 11/12 个合相窗口为正。第二颗星有一次 Gaia 与 TESS 同时曝光，但 Gaia 本身还不能确认增亮。</p>
    <p><b>孤立增亮。</b> Gaia DR4 4343557708431977344 的八个 CCD 在一次过境中一致偏亮约 3.1%。轨道与该次观测重合的概率低，缺少第二次独立事件。</p>
    <aside><b>零新增约束有多强？</b> 排除已知对照和备选轨道后，物理振幅注入仅有约 0.7% 通过局部恢复判据。当前未检出不足以排除这些系统存在自透镜，也不能据此给出发生率上限。</aside>
    <p class="note"><a href="{root}">phillippro / Gaia-DR4 / self-lensing</a>　·　<a href="{root}/survey/results">逐源结果与复算代码</a>　·　数据冻结于 2026 年 12 月 23 日</p>""",
    )
    page(
        "02   /   SELECTION",
        "从两套星表到合相的概率分布",
        f"""
    <p class="lead">双星自透镜要求致密伴星从亮星前方经过。倾角决定能否穿盘，轨道相位决定望远镜能否采到持续数小时的脉冲。这两个条件必须一起计算。</p>
    <h2>三条选样路径</h2>
    {
            table(
                "来源|轨道数|筛选与局限",
                [
                    (
                        "Gaia NSS",
                        "4,099",
                        "GAMS 质量筛选后 4,058 个，另有 41 个 Gaia 黑洞候选。",
                    ),
                    (
                        "NSS 补充",
                        "527",
                        "近侧向、明亮的天测与单线光谱解。183 个存在明显伴星光的风险。",
                    ),
                    (
                        "OpenOrbit",
                        "5,137",
                        "41 个黑洞候选、3,932 个 GAMS 匹配和 1,164 个质量函数候选。",
                    ),
                    (
                        "去重",
                        "5,807",
                        "两表重合 3,956 个。保留两套轨道分别试验，共 9,763 个解。",
                    ),
                ],
                "left",
            )
        }
    <p>从 GAMS 的 4,237,595 条记录中以 p_tr &lt; 0.01 得到 8,036 个目标，再筛查轨道质量和主星参数。p_tr 衡量普通主序多星解释的可能性。专门的 Gaia 黑洞表只保留等级 1 或 2 且有两星质量及倾角的解。完整扫描 OpenOrbit v2.4 共 4,141,690 条记录。</p>
    <p>首选解按 NSS、补充样本和 OpenOrbit 的顺序确定。黑洞名单优先在各自分支内识别，其他按伴星标称质量分组。1.20、1.44、2.50 个太阳质量为白矮星、过渡区、中子星质量段和其他大质量解的分界。多星、伴星光和主星质量偏差均可改变分类。</p>
    <h2>每次抽样重新求最小投影距离</h2>
    <p>对 NSS 联合抽取周期、偏心率、倾角、近心点幅角和近心时刻。OpenOrbit 在周期、偏心率、相位及四个 Thiele–Innes 常数的原始协方差中抽样。没有光谱方向约束时，两种升交点等权。在前合相附近求投影距离最小值，向各历元传播同一组参数。</p>
    <p>各解先取 8,192 组，初次穿盘 2 至 179 组的扩至 32,768 组。TIC 119830871 改用原有的 30,000 组 Gaia 天测与视向速度联合后验。共生成 96,023,856 组，剔除非物理及接触轨道后保留 89,716,893 组。</p>
    <div class="eq">δ ≈ (2 R<sub>E</sub>² − R<sub>WD</sub>²) / R<sub>★</sub>²　 ·　 R<sub>E</sub>² = 4 G M₂ z / c²</div>
    <p class="note">z 是合相时沿视线的星间距。大光源近似下计算盘内净放大，再按弦长、线性临边昏暗和曝光长度积分。一般采用 u = 0.5，低于 1.44 个太阳质量按 Nauenberg 白矮星半径扣除遮挡。TIC 119830871 沿用原有点透镜样本。只搜索正脉冲，有限抽样中未穿盘的系统仍可能有小概率事件。</p>""",
    )
    passed = v[v.stat_pass].sort_values("fit_factor")
    tt = [
        [
            str(q.source_id),
            f"{q.z_rep:.1f}",
            f"{q.z_neg:.1f}",
            f"{q.fit_factor:.2f}",
            "SLB6" if q.inspect else "排除",
        ]
        for q in passed.itertuples()
    ]
    page(
        "03   /   DETECTION",
        "九个统计触发中，八个伴随更强变暗",
        f"""
    <p class="lead">食双星的深食会扭曲局部基线，在附近制造周期性的正残差。对正负两个方向都做匹配，并检查所需放大是否符合物理量级，可以识别这类混淆。</p>
    {kpi([("881,956", "Gaia 有效 AF 测量"), ("104,837", "独立计权的过境"), ("9,927,468", "TESS 原始有效采样"), ("1,695", "源与扇区组合")])}
    <p>每次 Gaia 过境至少保留 5 个有效 CCD，误差经 CU5 修正，逐 CCD 积分后只给过境一次权重。TESS 将连续短曝光合并至约 10 分钟，保留原始长曝光和缺口，共 4,463,587 个测光点。各扇区去除局部直线趋势，周期短于 5 天的系统另投影掉前两个谐波。</p>
    <h2>按所需放大倍数排序的全部统计触发</h2>
    {table("Gaia DR4 源号|重复分数|反向峰值|拟合 / 预测|结论", tt, "compact")}
    <p class="note">反向峰值指对光变取反后的最大总分。实际判据将其与正向总分比较。八个排除对象均有更强的反向峰，且拟合振幅超过物理模板的 4 倍。这说明其信号与本次模型不符，未据此确定变星类型。</p>
    <h2>怎样处理多模板试探？</h2>
    <p>每个轨道解最多检验 128 个模板。按合相序号将数据分为两段，重复分数为总分和两段分数各自两倍中的最小值，再在模板中取最大。对 Gaia 过境序列和 TESS 各扇区分别循环错位，每次重做最大值搜索。初筛 1,999 次，高分尾部最多 199,999 次。</p>
    <p>重复分数至少 6，且局部重复假警率乘以 1,249 个实际检验解后不超过 0.01。再要求正向总分大于反向峰、振幅比在 0.25 至 4 之间，并检查伴星光。该门槛用于探索性筛选，不能解释为单源真实性的后验概率。</p>""",
    )
    paired = (
        pd.read_csv(R / "by_mission.csv")
        .groupby("mode")[["n", "recover", "repeat", "null"]]
        .sum()
    )
    pure = v[~v.control & ~v.alternate]
    test = pure.groupby("kind")[
        ["rec_phys", "n_inj", "repeat_phys", "n_inj_rep", "rec_null"]
    ].sum()
    test.loc["all"] = test.sum()
    rows = []
    for k, name in cat + [("all", "合计")]:
        a, b, c, d, e = map(int, test.loc[k])
        rows.append(
            [
                name,
                f"{a:,} / {b:,}",
                f"{a / b:.2%}",
                f"{c:,} / {d:,}",
                f"{c / d:.2%}",
                e,
            ]
        )
    page(
        "04   /   INJECTION",
        "采到合相，仍可能测不出增亮",
        f"""
    <p class="lead">在排除备选轨道和已知对照的首选解中，139,735 次物理振幅注入有 955 次被恢复。要求至少两次合相的重复通道，62,472 次试验中恢复 251 次。</p>
    <h2>按质量段统计的局部恢复率</h2>
    {table("分组|总分恢复 / 注入|比例|重复恢复 / 注入|比例|零振幅", rows, "compact")}
    <p class="note">各分母均要求至少一次可见增亮与采样重合。重复通道另须覆盖至少两个周期。两通道分别计分。零振幅列为同一批无信号对照中通过总分和形状判据的次数。分组按注入次数加权，不代表每颗星的平均效率。</p>
    <h2>同一批轨道，分别用两台望远镜恢复</h2>
    <p>对 863 个同时有两套时序的系统，使用相同的 100,209 组轨道、每解最多 96 个模板和 499 轮错位。只要任一任务命中即进入试验，单任务可能完全错过该次脉冲。</p>
    {bar(paired)}
    <p class="note">深蓝为总分恢复次数，绿色为重复通道恢复次数。零振幅对照通过总分的次数依次为 10、79、90。加入 Gaia 后总分恢复增加 102 次，重复通道增加 10 次。两任务的采样互补，联合增益因目标而异。</p>
    <h2>注入在哪一层进行？</h2>
    <p>每个解留出至多 256 个没有进入模板库的轨道样本。用真实时刻、曝光和稀释计算信号，注入循环错位的真实残差。对注入信号应用与数据一致的基线投影，固定孔径、误差和掩码。没有把光子重新注入原始像素，也没有重跑上游测光管线。</p>
    <p>要求超过错位最大分数的第 99 百分位，并分别高于 5 或 6，最佳模板与注入形状的余弦相似度至少 0.5。首选解的半倍、原幅和双倍振幅分别恢复 397、955、3,388 次。局部恢复尚未施加全样本显著性和人工复查门槛。</p>
    <aside>包括备选解和样本内 SLB6 时，963 个系统共提供 147,124 组留出轨道。三个非零振幅合计 441,372 次注入，另有 147,124 次零振幅对照。三种振幅共用噪声，不能当成独立样本。</aside>""",
    )
    page(
        "05   /   TESS",
        "两颗已报告候选体的增亮能否重现？",
        f"""
    <p class="lead">固定 Jimenez Alba 公开的 TESS 星历后，两颗星在不同扇区都能复现正脉冲。用 Gaia 星表的轨道不确定度重新搜索，两者均未通过全样本门槛。</p>
    <h2>逐次合相的五像素孔径增亮</h2>
    {events()}
    <p class="note">横轴短线标出各 TESS 扇区，各点按时间顺序等距排列。纵轴为相对两侧线性基线的平均增亮，单位 ppm。误差棒为局部白噪声估计，橙点为负残差。每个事件和左右基线各需至少三点。剔除质心偏移达到 0.05 像素的曝光，并屏蔽第一颗星已知的小行星污染时段。</p>
    {
            table(
                "量|TIC 63082902|TIC 52869343",
                [
                    ("公开周期 / 天", "10.2985747", "16.618589"),
                    (
                        "参考合相 BTJD / 窗宽",
                        "3271.875553 / 2.00 h",
                        "3679.654413 / 3.35 h",
                    ),
                    ("五像素中位数", "1,661 ppm", "1,093 ppm"),
                    ("逐次留一后中位数范围", "1,547–1,812 ppm", "882–1,323 ppm"),
                    ("三像素 / 九像素正事件", "9/9 · 9/9", "11/12 · 10/12"),
                    ("QLP 正事件及中位数", "8/8 · 1,309 ppm", "6/7 · 654 ppm"),
                    ("NSS 重复分数 / 局部假警率", "6.73 / 0.0025", "5.30 / 0.0010"),
                ],
                "compact",
            )
        }
    <p>每个扇区保留已测事件的间隔和数量，整体平移相位。两颗星各 50,000 次错位中均无一次达到原中位数。这个结果只说明固定星历与相位集中性相符。原星历也是从 TESS 搜索得到的，不能把该概率当成独立发现的显著性。</p>
    <aside><b>优先检验振幅。</b> TIC 63082902 的 NSS 模板条件峰值中位数约 814 ppm，低于五像素事件均值的中位数。两种统计量定义不同，差异仍值得用独立多色测光、主星半径和污染模型复核。不同孔径和 QLP 共享光子。</aside>""",
    )
    page(
        "06   /   SIMULTANEOUS",
        "TIC 52869343 的一次同步观测",
        f"""
    <p class="lead">Gaia 的一次过境落在 TESS 第 6 扇区的一次 30 分钟曝光内。两台望远镜都测到微弱正残差，但单次测量均低于 1σ。现有信息支持继续观测，尚不足以确认自透镜。</p>
    <h2>按公开星历命中的三次 Gaia 过境</h2>
    {transit()}
    <p class="note">左列为 BTJD，横轴为相对全时段基线的 Gaia G 波段残差，单位 ppm。三个点来自 25 个有效 CCD。误差棒包括过境间散布。加权平均为 +651 ± 829 ppm。</p>
    {
            table(
                "第 6 扇区|曝光中心 BTJD|距 Gaia 中心|局部残差",
                [
                    ("Gaia AF", "1469.328152", "0.00 min", "+531 ± 1,766 ppm"),
                    (
                        "TESS 五像素",
                        "1469.326199",
                        "−2.81 min",
                        "+879 ppm，散布 1,570 ppm",
                    ),
                ],
            )
        }
    <p>同步过境在预期合相中心之前约 1.29 小时。上图相对全时段基线给出 +1,063 ppm，表中改用相邻非事件过境作局部比较。两个数值来自同一时刻，不能重复计入。TIC 63082902 最近一次 Gaia 过境在中心前 1.89 小时，位于两小时全宽窗口以外。</p>
    <h2>星历改变后，增亮仍在吗？</h2>
    {
            table(
                "TIC 52869343 的星历|五像素正事件|中位增亮|加权均值与白噪声误差",
                [
                    ("公开 TESS 星历", "11/12", "1,093 ppm", "1,100 ± 209 ppm"),
                    ("Gaia 参考轨道", "11/12", "734 ppm", "754 ± 211 ppm"),
                    ("Gaia RVS 圆轨道", "11/12", "831 ppm", "1,016 ± 205 ppm"),
                ],
                "compact",
            )
        }
    <p>53 条 RVS 中采用 52 条，稳健圆轨道拟合给出周期 16.61909 ± 0.00206 天。传播至 BTJD 3679.67 附近时，时刻形式误差约 0.355 天，明显超过脉冲宽度。第 110 扇区的强变暗伴随约 0.42 像素质心位移，剔除异常曝光后不再显著。</p>
    <aside><b>下一次检验。</b> NSS 与 OpenOrbit 分别给出约 1.23、1.28 个太阳质量。建议先增加高精度 RV 锁定星历，再做未参与本次选相的连续多色测光，覆盖脉冲前后基线。现有放大幅度不能区分大质量白矮星和中子星。</aside>""",
    )
    page(
        "07   /   VALIDATION",
        "已知系统、孤立增亮与重点非检出",
        f"""
    <h2>两颗已知自透镜双星校验了什么？</h2>
    {
            table(
                "系统|TESS 正事件|中位数|固定星历重复分数|最近 Gaia 时差",
                [
                    ("SLB5 · TIC 272090787", "9/9", "951 ppm", "21.58", "−38.23 h"),
                    ("SLB6 · TIC 382044802", "43/43", "302 ppm", "21.18", "−12.42 h"),
                ],
                "compact",
            )
        }
    <p>两者都通过固定星历的 TESS 检验，但 Gaia 均错过名义脉冲。严格的 GAMS 筛选会漏掉这两颗星。加入近侧向单线光谱样本后，SLB6 在传播星历误差的搜索中仍有 20.20 的重复分数，校正后假警率约 0.00625。SLB5 只作外部正对照。</p>
    <h2>两次孤立 Gaia 强增亮的逐 CCD 复核</h2>
    {
            table(
                "Gaia DR4 源号|初始增亮|CCD 内 χ² / 自由度|局部假警率|结论",
                [
                    (
                        "1893450424231141504",
                        "5.22%",
                        "346.67 / 7",
                        "7.0% · NSS",
                        "离群 CCD",
                    ),
                    (
                        "4343557708431977344",
                        "3.13%",
                        "3.71 / 7",
                        "3.9% · OO",
                        "单次待查",
                    ),
                ],
                "compact",
            )
        }
    <p>第一颗星由标记为 128 的 AF7 主导。对全部过境统一剔除此标记后，仅剩 1.20σ。第二颗星的 8 个有效 CCD 跨 34 秒，逐个去掉后仍增亮 2.97% 至 3.33%。相隔 1.78 小时的下一次过境已恢复基线，落在最佳模板之外。</p>
    <p>第二颗星仅有 3/26,103 个有效 OpenOrbit 轨道样本命中观测，NSS 无命中。即使事先固定这个位置，亮度秩也仅为 1/75。过境间共同标定偏差、混光或耀斑仍待排查。错位时对相等分数计入尾部，避免将同一次过境的重复排列当作新证据。</p>
    <h2>黑洞候选和 TIC 119830871</h2>
    {
            table(
                "系统 / 轨道|穿盘概率|局部重复假警率|总分恢复|重复恢复",
                [
                    ("Gaia-BHOI-004 · NSS", "34.80%", "0.411", "73/256", "23/256"),
                    ("BH 38 · OpenOrbit", "60.14%", "0.998", "6/256", "1/256"),
                    ("TIC 119830871 · Gaia + RV", "73.86%", "0.802", "21/256", "4/256"),
                    ("TIC 119830871 · OpenOrbit", "69.49%", "0.915", "9/256", "0/256"),
                ],
                "compact",
            )
        }
    <p>BH 38 纯天测解带有质量标记。其 35 条 RVS 数据均带异常标记，仅用作圆轨道敏感性检验。穿盘概率约 45%，重复假警率 0.602，结论仍为未检出。</p>
    <aside><b>TIC 119830871。</b> Gaia 天测与 RV 样本中，约 38.4% 同时满足穿盘及 Gaia 采样命中。即使观测命中，达到局部总分门槛的比例也只有 8.2%。该结果不足以排除暗伴星，也无法据此判定其为中子星。</aside>""",
    )
    page(
        "08   /   REPRODUCIBILITY",
        "结论边界与复算入口",
        f"""
    <p class="lead">本轮结果适用于所选星表、可获取的测光、物理模板和筛选条件。扩大样本时，最需要量化的是轨道选样造成的漏检，以及相关噪声对低振幅脉冲的影响。</p>
    <h2>影响结论的限制</h2>
    <p><b>样本选择。</b> 严格暗伴星筛选对已知自透镜并不完备。部分黑洞条目缺少质量或倾角。TESS 优先获取预计能覆盖合相的扇区，1,161 个目标中 185 个没有进入 TESS 联合测光。没有时序或没有模板命中的目标不作否定判断。</p>
    <p><b>边界事件。</b> 例如 Gaia DR4 3156808526000111488 的单次匹配只来自 TESS 第 44 扇区开头三个点，缺少事件前基线，目标光占比也仅约 26%。此类单侧窗口不纳入可靠候选。</p>
    <p><b>物理与星历。</b> 星表形式协方差无法覆盖全部多峰、周期别名和非高斯后验。多数系统固定质量与半径。主星半径来自表面重力或质量幂律。点透镜盘外翼、掠过和双星光度比的不确定性会改变恢复效率。</p>
    <p><b>测光系统误差。</b> TESSCut 以邻星估计稀释，QLP 与 PDCSAP 主检验的剩余稀释因子设为 1。不同波段共享近似脉冲形状。循环错位保留部分相关噪声，但不能完全模拟扫描角、扇区边缘或周期相关的仪器误差。</p>
    <p><b>统计解释。</b> 局部恢复率不含全局和人工审查损失。最高分尾部可能只有零个超越，局部概率下限为 1/200,000。跨星表、跨孔径或固定已发表星历的复核都不能提供完全独立的发现概率。</p>
    <h2>复算顺序</h2>
    <p><a href="{root}/survey">进入 GitHub 的 self-lensing / survey</a>，安装 requirements.txt。将随附的 Gaia_DR4_SelfLens_Data.zip 解压至该目录，先运行 verify.py 检查 2,166 个数据文件。依次运行 screen.py、search.py 与 summarize.py，随后按说明复核各项专项检验。</p>
    <p class="note">完整结果见 catalogue.csv、geometry.csv、vetting.csv。by_mission.csv 记录双任务比较。reported_events.csv、fixed_af.csv、overlap.csv 与 single_visit.csv 给出逐事件记录。保留 64 位源号精度。</p>
    <h2>主要依据与数据致谢</h2>
    <p class="note">El-Badry 等，<a href="https://arxiv.org/abs/2612.30798">OpenOrbit</a>　·　Shahaf 等，<a href="https://arxiv.org/abs/2612.15890">GAMS</a>　·　Kawahara 等，<a href="https://arxiv.org/abs/2612.16695">已知自透镜双星</a>　·　Jimenez Alba，<a href="https://doi.org/10.5281/zenodo.25403884">TESS 双候选报告，2026-12-19</a>。大光源近似见 <a href="https://doi.org/10.1086/376833">Agol 2003</a>，白矮星半径见 Nauenberg 1972, ApJ 175, 417。</p>
    <p class="note">数据来自 ESA/Gaia/DPAC、Gaia@AIP、Flatiron、NASA TESS/MAST、SPOC 和 MIT QLP。Gaia 测光标定见 Evans 等。This product makes use of public data provided by ESA/Gaia/DPAC/CU5 and prepared by Saad Ahmed and Dafydd Wyn Evans.</p>""",
    )
    if full:
        g = pd.read_csv(R / "geometry.csv")
        names = {
            668547707285277440: "TIC 63082902",
            5583084926455785728: "TIC 52869343",
            1957170078000152064: "TIC 119830871",
        }
        rows = []
        for sid, name in names.items():
            for r in g[g.source_id == sid].itertuples():
                rows.append(
                    [
                        name,
                        r.origin,
                        f"{r.P:.6f}",
                        f"{r.i:.2f} ± {r.si:.2f}",
                        f"{r.p_plus:.2%}",
                        f"{r.timing_h:.2f}",
                        f"{r.duration_h:.2f}",
                    ]
                )
        page(
            "09   /   APPENDIX",
            "附录　合相时间误差与脉冲宽度",
            f"""
        <p class="lead">对短周期双星，即使周期只差几分钟，多年后合相时刻也可能偏离整个脉冲宽度。三颗重点系统展示了固定星历与传播误差后搜索的区别。</p>
        <h2>同一目标的两套轨道约束</h2>
        {table("目标|轨道|周期 / 天|倾角 / °|净增亮|时刻 / h|全宽 / h", rows, "compact")}
        <p class="note">周期与倾角为该分支星表输入值。“净增亮”为正脉冲的几何抽样比例。“时刻”为靠近参考历元、主节点分支有效合相时间第 84 与第 16 百分位之差的一半。“全宽”为穿盘且正增亮时的持续时间中位数。TIC 119830871 的 NSS 行抽样使用原 Gaia 天测与 RV 联合后验。</p>
        <h2>怎样决定下一步观测？</h2>
        <p><b>TIC 63082902。</b> NSS 合相时间半区间约为脉冲全宽的 4 倍，且无 RV 定向时还存在另一节点分支。先用原始 TESS 目标像素检验同相位差分光心，再用不参与发现的多色光变检验偏大的脉冲振幅。</p>
        <p><b>TIC 52869343。</b> 公开星历下 TESS 脉冲中位数约千分之一。若要仅靠一次无红噪声的事件获得 5σ 的平均增亮，需要将事件内外差的误差控制在约 200 ppm。实际安排还应留出相关噪声和定位基线的余量。</p>
        <p><b>TIC 119830871。</b> 联合轨道样本对时刻的约束明显较好。三个 TESS 扇区的既有数据恢复率仍低，适合事先锁定星历，叠加多个独立周期。将此前已用 TESS 重加权的后验再用于同一段光变显著性检验会重复使用数据。</p>
        <aside>可复核的下一步是将后续观测设为独立检验集。观测前固定周期、参考时刻、误差传播、脉冲宽度和排除规则。提前保留等长的错相窗口，并同时跟踪比较星、背景与质心。</aside>
        <p class="note">对应数据列为 geometry.csv 中的 timing_h、duration_h 与 p_plus。按给定历元排程时须用每条轨道的 t₀ + nP 重新计算分位数，不能将上表中的参考时刻误差直接沿用到未来年份。</p>""",
        )
    doc = (
        '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>Gaia DR4 与 TESS 双星自透镜搜索</title><style>'
        + style
        + "</style></head><body>"
    )
    for j, (tag, title, body) in enumerate(pages, 1):
        doc += f"<section><header><span>{tag}</span>GAIA DR4　 /　 BINARY SELF-LENSING</header><main><h1>{title}</h1>{body}</main><footer><span>{j:02d}　 /　 {len(pages):02d}</span>Gaia DR4　 ·　 双星自透镜　 /　 NSS　×　OpenOrbit　×　TESS　　 2026.12.23</footer></section>"
    return HTML(string=doc + "</body></html>").render()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--appendix", action="store_true")
    p.add_argument("--output", type=Path, default=base.parent / "study.pdf")
    args = p.parse_args()
    output = build(args.appendix)
    for i, page in enumerate(output.pages):
        bounds = {
            b.element_tag: round(
                b.position_y + b.height + b.padding_top + b.padding_bottom
            )
            for b in page._page_box.descendants()
            if b.element_tag in ["main", "footer"]
            and b.__class__.__name__ == "BlockBox"
        }
        print(i + 1, bounds)
    output.write_pdf(args.output)
