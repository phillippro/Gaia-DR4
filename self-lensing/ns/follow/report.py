"""Chinese follow-up note for the 2026-12-30 snapshot. Recheck narrative when data change."""

from pathlib import Path
import pandas as pd
import numpy as np
from weasyprint import HTML

D = Path(__file__).resolve().parent
base = "https://github.com/phillippro/Gaia-DR4/tree/main/self-lensing/ns/follow"
teal = "#007970"
dark = "#163953"
rust = "#b0482d"
soft = "#506a7d"


def read(s):
    return pd.read_csv(D / (s + ".csv"))


def tab(headers, rows):
    row = lambda cells, k: "<tr>" + "".join(f"<{k}>{v}</{k}>" for v in cells) + "</tr>"
    return (
        "<table>"
        + row(headers.split("|"), "th")
        + "".join(row(r, "td") for r in rows)
        + "</table>"
    )


def box(s):
    return "<aside>" + s + "</aside>"


def cap(s):
    return '<div class="cap">' + s + "</div>"


def svg(h):
    return f'<svg viewBox="0 0 680 {h}" xmlns="http://www.w3.org/2000/svg">'


def line(x, y, X, Y, col="#ccdadf", width=1):
    return f'<line x1="{x}" y1="{y}" x2="{X}" y2="{Y}" stroke="{col}" stroke-width="{width}"/>'


def txt(x, y, s, col=soft, anchor="middle", sz=13):
    return f'<text x="{x}" y="{y}" font-size="{sz}" text-anchor="{anchor}" fill="{col}">{s}</text>'


def phase():
    s = svg(218)
    a = read("ground/phase")
    x = lambda v: 55 + v * 23.8 + 285.6
    y = lambda v: 97 - 19 * v
    for q in [-4, -2, 0, 2, 4]:
        s += line(x(-12), y(q), x(12), y(q), soft if q == 0 else "#d6e2e6") + txt(
            43, y(q) + 4, q, soft, "end"
        )
    for q in range(-12, 13, 3):
        s += txt(x(q), 190, str(q))
    s += line(x(0), 8, x(0), 175, "#a6bbc8", 1.5) + txt(
        340, 214, "相对 B1 前合相的偏移（小时）"
    )
    for lab, name, c, xx in [
        ("direct", "直接测光", teal, 65),
        ("sub_ref", "差分测光", rust, 499),
    ]:
        b = a[(a["sample"] == lab) & (abs(a.offset_h) < 12.4)].sort_values("offset_h")
        pts = " ".join(f"{x(i):.2f},{y(j):.2f}" for i, j in zip(b.offset_h, b.score))
        s += f'<polyline fill="none" stroke="{c}" stroke-width="2.5" points="{pts}"/>'
        s += line(xx, 10, xx + 22, 10, c, 3) + txt(xx + 28, 14, name, c, "start")
        s += f'<circle cx="{x(0)}" cy="{y(b[b.offset_h==0].score.iloc[0])}" r="4.3" fill="{c}"/>'
    return s + "</svg>"


def uv():
    a = read("archives/nuv_stamps")
    table = read("archives/uv")
    s = svg(224)
    for v, x0 in [(1, 70), (2, 395)]:
        b = a[a.visit == v]
        xx = b.x.min()
        yy = b.y.max()
        x = lambda z: x0 + 10 * (z - xx)
        y = lambda z: 6 + 10 * (yy - z)
        for j in b.itertuples():
            c = np.sqrt(j.photons / 17)
            color = "rgb(%d,%d,%d)" % (13 + c * 240, 43 + c * 196, 68 + c * 89)
            s += f'<rect x="{x(j.x)}" y="{y(j.y)}" width="10.1" height="10.1" fill="{color}"/>'
        for i, r in enumerate(
            table[(table.visit == v) & (table.band == "nd")].itertuples()
        ):
            cx = x(r.x0) + 5
            cy = y(r.y0) + 5
            c = "#ffce60" if i == 0 else "#f7fbff"
            s += f'<circle cx="{cx}" cy="{cy}" r="11" stroke="{c}" stroke-width="1.7" fill="none"/>'
            s += txt(cx + 14, cy + 3, ["T", "A", "B"][i], c, "start", 13)
        s += txt(
            x0 + 95,
            218,
            ["第一次观测　目标占 24.6%", "第二次观测　目标占 13.5%"][v - 1],
            dark,
        )
    return s + "</svg>"


def rv():
    v = read("rv/trials").query("cycle==347 and truth=='cross_TESS'")
    s = svg(177)
    for a in [0, 10, 20, 30, 40]:
        s += line(45, 145 - a * 3, 645, 145 - a * 3) + txt(
            35, 149 - a * 3, a, soft, "end"
        )
    for n in [2, 3, 4, 5, 6, 8]:
        s += txt(55 + (n - 2) * 96, 167, str(n) + " 次")
    for sig, c, xx in [(1000, rust, 236), (500, teal, 383), (200, dark, 535)]:
        b = v[
            v.plan.str.endswith("_" + str(sig)) & v.plan.str.startswith("fit_")
        ].sort_values("n_rv")
        xy = [(55 + (r.n_rv - 2) * 96, 145 - r.abs68_min * 3) for r in b.itertuples()]
        for i, (x, y) in enumerate(xy):
            if i:
                s += line(*xy[i - 1], x, y, c, 2)
            s += f'<circle cx="{x}" cy="{y}" fill="{c}" r="3.6"/>'
        s += line(xx, 8, xx + 18, 8, c, 3) + txt(
            xx + 26, 12, f"{sig/1000:.1f} km/s", c, "start", 12
        )
    return s + "</svg>"


pages = []


def add(topic, title, intro, body):
    n = len(pages) + 1
    pages.append(
        f'<section><header><b>GAIA DR4　 /　SELF-LENSING</b><span>{topic}　 ·　 2026.12.30</span></header><main><h1>{title}</h1><div class="intro">{intro}</div>{body}</main><footer><a href="{base}">Gaia-DR4　 /　self-lensing　 /　ns　 /　follow</a><span>候选系统复核　　 0{n}　 /　07</span></footer></section>'
    )


add(
    "观测决策",
    "两颗自透镜候选体，先测哪一颗？",
    "两颗系统均未确认中子星自透镜。近期最有判别力的观测是连续拍摄 TIC 52869343 的一次前合相。冷湖可先为 TIC 119830871 补测径向速度，再安排两晚测光。",
    """
<h2>第一优先　TIC 52869343 的六小时连续测光</h2>
<p>南非 Sutherland 的建议时段是 <b>2027 年 1 月 21 日 20:11 至 22 日 02:11 UTC</b>，即北京时间 1 月 22 日 04:11–10:11。预测合相中心为 23:16 UTC。星历来自已有 Gaia 天测、径向速度和 TESS 的联合轨道 B1，已限定伴星穿过主星投影圆面。</p>
<p>在 B1 的 1,600 条轨道中，95.19% 能在这六小时内覆盖完整脉冲及前后各半小时基线。ASAS-SN 给出的增亮幅度约为同采样点透镜预期的 9–12 倍。连续光变可直接检查峰值、持续时间、对称性与目标位置。</p>
<h2>第二优先　TIC 119830871 的六次 RV 和两晚测光</h2>
<p>建议 2027 年 5–7 月用同一光谱仪取得 6 次有效径向速度（RV）。每次总误差 0.5 km/s 时，模拟中有 94.3% 的 8 月合相预报误差不超过半小时。按更新的星历，在 8 月 17 日和 9 月 18 日两晚各连续测光 5 小时，每分钟采样一次。</p>
"""
    + tab(
        "要回答的问题|当前证据|最直接的检验",
        [
            ["南天增亮是否复现", "两种测光共用原片", "在 B1 时刻取得独立光变"],
            ["冷湖何时可以看到", "预测对 TESS 扇区敏感", "先测 RV，再移动测光时段"],
            ["透镜是否为中子星", "大质量白矮星仍可解释", "独立约束伴星半径或光度"],
        ],
    )
    + box(
        "观测与模拟的界限　此次取得的是存档数据和复算结果。所有 2027–2029 年窗口均为预报，未申请望远镜时间。文中概率不含天气、设备可用率和排班冲突。"
    )
    + cap(
        "NGTS 时段见第 6 页，TRAPPIST 和 SPECULOOS 见第 7 页。上轮共筛查 845 个源。本次只对两颗目标做定向检验。TIC 52869343 与 TIC 119830871 的 Gaia DR4 源号分别为 5583084926455785728 和 1957170078000152064。"
    ),
)
add(
    "TIC 52869343　 /　实测",
    "多次合相出现正偏离，振幅仍难解释",
    "更新 ASAS-SN 直接测光，并加入同一批图像的差分测光。采用约 16.619 天的 B1 星历，每个相机、视场、波段、孔径及轨道周期单独拟合零点。",
    "<h2>预报相位附近的增亮分数</h2>"
    + phase()
    + cap(
        "每个相位重新拟合零点。实心点为预报相位。纵轴是模板系数除以分周期零假设尺度。全周期 800 个试探相位中，直接测光排第 1，差分排第 2。相邻模板相关，不能由此计算全局显著性。"
    )
    + tab(
        "检验项目|直接测光|差分测光",
        [
            ["质控后曝光数", "10,815", "12,032"],
            ["按周期拟合的系数", "10,074 ppm", "7,122 ppm"],
            ["按周期重采样的中央 95% 区间", "6,526–15,153 ppm", "3,091–12,114 ppm"],
            ["同周期内外对照中系数为正", "19 / 22 个周期", "17 / 24 个周期"],
            ["同日内外对照的系数及噪声尺度", "2,694 ± 6,142 ppm", "682 ± 8,989 ppm"],
        ],
    )
    + """<p>固定 10,716 次共同曝光及相同权重，两种处理分别给出 10,020 和 9,901 ppm，相差 119 ppm。两套产品共享原片，不能把显著性合并。同一采样和统计量下，点透镜投影均值约 810 ppm，考虑白矮星遮挡后为 783 ppm。</p>"""
    + box(
        "严格要求同一相机在同一 BTJD 整日内同时测到脉冲内外，只剩 3 个周期的 18 次曝光。差分测光另有 3 个负向相位格点比预报相位的正偏离更强。现有数据无法解析单夜脉冲形状。"
    )
    + cap(
        "脉冲内外要求曝光的 B1 覆盖比例分别 ≥50% 和 <5%。区间来自 20,000 次整周期重采样，不含额外系统误差。"
    ),
)
south = read("south/southern")
names = {"CPT": "Sutherland", "COJ": "Siding Spring", "LSC": "Cerro Tololo"}
add(
    "TIC 52869343　 /　预报",
    "一次连续测光能区分多大的脉冲？",
    "优先在南半球检验大幅增亮是否重复。假设有与 B1 持续时间相似、峰值 7,000 ppm 的脉冲，连续六小时比稀疏的单夜采样更容易给出明确结果。",
    "<h2>2027–2028 年可优先考虑的时段</h2>"
    + tab(
        "站点|开窗时间（UTC）|结束（UTC）|覆盖率¹|月距",
        [
            [
                names[r.site],
                r.start_UTC,
                r.end_UTC[5:],
                f"{100*r.p_block_given_B1:.1f}%",
                f"{r.moon_sep:.0f}°",
            ]
            for r in south[south.p_block_given_B1 > 0.6].itertuples()
        ],
    )
    + cap(
        "¹ 按 B1 已穿盘条件计算，包含脉冲和两侧各 30 分钟。目标高度至少 30°，太阳低于 −15°。月距取合相中心。2027 年 1 月首选时段的最低目标高度约 30.4°，合相时月高约 31°。"
    )
    + "<h2>2027 年 1 月首选窗口的检验功效</h2>"
    + tab(
        "每分钟白噪声 / 相关噪声|趋势阶数|B1 物理脉冲|7,000 ppm 脉冲",
        [
            ["2,000 / 300 ppm", "一次", "54.7%", ">99.9%"],
            ["2,000 / 300 ppm", "二次", "12.0%", "97.9%"],
            ["4,000 / 600 ppm", "一次", "14.1%", ">99.9%"],
            ["4,000 / 600 ppm", "二次", "3.9%", "90.2%"],
        ],
    )
    + cap(
        "表中功效以完整覆盖为条件。对 1,600 条轨道积分每分钟曝光，固定一个 B1 平均模板，按单侧 1% 假警率计算高斯检验功效。相关时间 45 分钟。7,000 ppm 是假设的峰值，并非 ASAS-SN 的箱形系数。"
    )
    + """<p>应保留原图并同时测量比较星、目标质心、背景和像宽。优先保持同一滤镜的连续采样。有第二台设备时再做同步异色检验。用窗外数据先确定去趋势方法，单独报告对二次趋势的敏感性。</p>"""
    + box(
        "如果达到预设精度仍未见大幅增亮，可质疑它是否按 B1 星历稳定重复。对约千 ppm 的真实自透镜脉冲，同一晚的排除能力弱得多。"
    )
    + cap(
        '站址取自 <a href="https://lco.global/observatory/sites/">Las Cumbres Observatory</a>。五分钟网格，以质心光行时改正后比较。执行前需复核历表、地球自转参数和站点限制。'
    ),
)
plan = read("rv/plans").query("plan=='robust_6'")
add(
    "TIC 119830871　 /　RV 模拟",
    "六次径向速度能把时刻定到多准？",
    "用 131 次 Gaia 天测与 56 次有效速度重拟合轨道，再用 TESS 更新抽样权重。针对会穿盘的轨道，模拟 4,096 组未来观测，检验 8 月 17 日晚的合相预报。",
    "<h2>合相绝对时间误差的第 68 百分位（分钟）</h2>"
    + rv()
    + cap(
        "各曲线分别优化采样，假设使用同一光谱仪，另拟合常数零点。每次总误差 0.5 km/s 时，4 次优化观测约 17 分钟，6 次约 15 分钟。下表的方案额外考虑了丢失任一晚的影响。"
    )
    + "<h2>建议的六个冷湖光谱观测中点</h2>"
    + tab(
        "2027 年北京时间|目标高度|月距|预报 RV¹|变化率（km/s/h）",
        [
            [
                r.mid_CST[5:16],
                f"{r.alt:.1f}°",
                f"{r.moon_sep:.0f}°",
                f"{r.rv_pred_Gaia_kms:+.1f}",
                f"{r.slope_kms_hr:+.2f}",
            ]
            for r in plan.itertuples()
        ],
    )
    + cap(
        "¹ 采用 Gaia 零点，单位 km/s。每个中点前后 15 分钟满足高度和天光要求。合相附近 30 分钟可变约 0.92 km/s，建议分段积分，记录通量加权中点，并按曝光积分拟合速度。"
    )
    + """<p>六次方案的绝对误差第 68 和第 95 百分位为 15.6 和 30.9 分钟。任意缺一次时，第 68 百分位在 16.1–18.8 分钟间。加入未建模的 0.5 km/s 同周期活动后为 19.4 分钟。若单次有效误差变为 1 km/s，误差为 27.3 分钟。</p>"""
    + box(
        "在 8 月 17 日晚，提前固定四小时最佳时段的完整覆盖概率为 8.30%。先取得六次 RV，按更新星历移动四小时时段，预期可达 17.16%。整晚几何上限约 18.08%。"
    )
    + cap(
        "预报采用 Gaia 五个轨道参数的局部高斯先验与非线性速度模型，未搜索其他周期峰。各方案共享注入真值，未实际获得新速度。"
    ),
)
add(
    "TIC 119830871　 /　判别能力",
    "复测脉冲与识别中子星的难度不同",
    "建议在北京时间 2027 年 8 月 17 日晚和 9 月 18 日晚，依据新 RV 星历各选连续 5 小时。若没有补到 RV，宜尽量覆盖整晚。",
    "<h2>更新星历后，每晚拍多久合适？</h2>"
    + tab(
        "每晚时长|两晚都完整|完整时联合恢复|完整且恢复|再要求两晚各自得分 ≥2",
        [
            [
                f"{r.hours_each} 小时",
                *[
                    f"{100*v:.2f}%"
                    for v in [
                        r.p_full,
                        r.p_rec_if_full,
                        r.p_rec_and_full,
                        r.p_supported_and_full,
                    ]
                ],
            ]
            for r in read("tianyu/adaptive").query("plan=='both'").itertuples()
        ],
    )
    + cap(
        "天语假设每分钟一次，白噪声 2,000 ppm，相关噪声 300 ppm、时标 45 分钟，目标光占 90%。五小时方案有 3,041 条双夜完整的抽样，每条加 5 份独立噪声。15,205 次注入恢复 6,592 次，空白检验假警率 0.91%。"
    )
    + """<p>这是模拟场景，尚需实测非合相夜的噪声。无新 RV 时，整晚双夜联合恢复率在完整覆盖条件下为 34.4%，若每小时只拍一分钟则降至 0.63%。忽略相关噪声可把标称 1% 的假警率推高到约 8%。</p>
<h2>GALEX 两次近紫外观测均由邻星主导</h2>"""
    + uv()
    + cap(
        "原始 19 × 19 像素计数图，统一平方根拉伸。T 为目标，A、B 为邻星。按 Gaia 自行回推位置，以同场星标定点扩散函数。目标在三源总光中的占比随配准和模型变化，分别为 18.8–27.8% 与 9.3–14.9%。"
    )
    + """<p>源表的近紫外 18.79 等混入两颗邻星。远紫外两访合计给出恒定源单侧 95% 上限约 0.168 次/秒，仍容许冷白矮星。公开光谱检索未取得新增独立 RV，TESS 也未增加扇区。ESO 主站查询失败，LAMOST DR13 需要登录。</p>"""
    + box(
        "8 月完整覆盖时的点透镜峰值中位数约 773 ppm。固定其余参数，半径 0.004 R☉ 的暗白矮星仅改变约 22 ppm。即使测到重复脉冲，仍需独立鉴别伴星。"
    )
    + cap(
        "数据来自 ESA / Gaia / DPAC、TESS / MAST、GALEX、ASAS-SN Sky Patrol V3。原始查询、方法与选样条件见页脚链接。"
    ),
)
vis = read("ngts/visibility").query("alt_cut==30 and sun_cut==-15").set_index("cycle")
power = (
    read("ngts/power")
    .query("baseline_degree==1 and common_ppm==300")
    .set_index(["cycle", "telescopes"])
)


def spans(c):
    r = vis.loc[c]
    return [
        r.center_UTC[:10],
        r.start_UTC[-5:] + "–" + r.end_UTC[-5:],
        r.center_UTC[-5:],
    ] + [f"{100*x:.1f}%" for x in (r.p_center, r.p_full, r.p_both_baselines)]


def detect(c):
    return [vis.loc[c].center_UTC[:10]] + [
        f"{100*power.loc[(c,n),col]:.1f}%"
        for col in ["p_positive_7k", "p_positive_B1"]
        for n in [1, 8]
    ]


add(
    "TIC 52869343　 /　NGTS",
    "NGTS 何时能拍到完整脉冲？",
    "建议用多台望远镜同时拍摄 TIC 52869343。2027 年 2 月可检验大幅增亮是否复现。要测量完整轮廓，优先考虑 2028 年 2 月和 2029 年 1 月。",
    "<h2>智利帕拉纳尔的几何窗口（UTC）</h2>"
    + tab(
        "日期|可用时段|中心|含中心|完整脉冲|另含双侧基线",
        [spans(i) for i in [44, 47, 65, 68, 89]],
    )
    + cap(
        "采用目标高度 ≥30°、太阳高度 ≤−15°，在合相前后各 7 小时内每 2 分钟计算。北京时间加 8 小时。最后一列要求脉冲前后各有 30 分钟。所有比例均以 B1 穿盘模型为条件。"
    )
    + """<p>2027 年 1 月 21 日 23:16 UTC，帕拉纳尔的太阳仍在地平线上方约 3°，适合南非的首选时段不能照搬。2 月 24 日可平均覆盖 74% 的脉冲。若容许跟踪到高度 20°，拍至 06:39 UTC，完整覆盖可升至 42.6%，但低高度测光误差可能更大。</p>"""
    + "<h2>单晚检出概率的模拟（单侧假警率 1%）</h2>"
    + tab(
        "日期|0.7% · 单台|0.7% · 8 台|B1 · 单台|B1 · 8 台",
        [detect(i) for i in [47, 68, 89]],
    )
    + cap(
        "B1 峰值中位数 871 ppm，持续时间中位数 3.41 小时。按单台每分钟 7,500 ppm 白噪声、各台共享 300 ppm 相关噪声（45 分钟）模拟。拟合一次趋势，用固定平均模板检验可见片段。未要求完整覆盖，未计混光和天气。"
    )
    + """<p>目标 DENIS I = 12.47 ± 0.03 等。若 8 台共用的相关噪声增至 600 ppm 并拟合二次趋势，2027 年 2 月对 0.7% 和 B1 脉冲的检出率降至 90.1% 和 5.1%。建议先在相近气团质量下测一晚对照数据，保留原始采样，再按分钟合并。</p>"""
    + box(
        "档案核查　NGTS DR1、DR2 的 72 个不同巡天场均未覆盖目标，最近场中心相距 6.78°。可另询后续数据和专门跟踪。TIC 119830871 中天仅约 25.3°，建议由北半球观测。"
    )
    + cap(
        '依据　<a href="https://arxiv.org/abs/1710.11100">Wheatley 等的仪器实测</a> · <a href="https://www.eso.org/rm/api/v1/public/releaseDescriptions/154">ESO DR2 场表</a> · <a href="https://www.eso.org/public/teles-instr/paranal-observatory/ngts/">NGTS 站点</a> · DENIS J064817.6−330104。噪声参数为情景假设，尚无该星的 NGTS 实测精度。'
    ),
)

chile = (
    pd.concat([read("chile/" + name) for name in ["TRAPPIST-South", "SPECULOOS-South"]])
    .query("alt_cut==30 and sun_cut==-15 and cycle in [47,68,89]")
    .sort_values(["cycle", "site"])
)
north = (
    read("north/windows")
    .query("site!='SAINT-EX' and cycle in [346,349] and p_full>0.1")
    .sort_values(["cycle", "site"])
)
add(
    "TRAPPIST　 /　SPECULOOS",
    "按目标分配南北站观测",
    "TIC 52869343 可由智利两站独立检验增亮。TIC 119830871 建议在加那利群岛和摩洛哥观测，配合冷湖，检验连续几个轨道周期内信号是否重复。",
    "<h2>TIC 52869343　南站时段（UTC）</h2>"
    + tab(
        "日期|台站|连续测光|含中心|完整|含双侧基线",
        [
            [
                r.center_UTC[:10],
                r.site.replace("-South", "-S"),
                r.start_UTC[-5:] + "–" + r.end_UTC[-5:],
                *[f"{100*q:.1f}%" for q in [r.p_center, r.p_full, r.p_both_baselines]],
            ]
            for r in chile.itertuples()
        ],
    )
    + cap(
        "沿用第 6 页条件。2027 年 2 月 24 日预测中心为 04:59 UTC，中央 95% 约为 04:28–05:49。若允许跟踪至 20°，TRAPPIST-S 拍到 06:51 时几何完整率为 70.9%，仅 7.8% 还包含双侧基线。"
    )
    + """<p>优先用 SPECULOOS 一台 1 米光学镜连续拍 I+z′，由 TRAPPIST 60 厘米镜同步复核。两站经度相近。若单台每分钟白噪声 2,500 ppm、相关噪声 300 ppm，拟合线性趋势，2 月 24 日两站各有约 96% 的概率检出 0.7% 脉冲，对 B1 小脉冲均仅约 9%。</p>"""
    + "<h2>TIC 119830871　北站时段（2027 年 UTC，次日结束）</h2>"
    + tab(
        "台站|开始|结束|若穿盘，完整含基线|计入不穿盘轨道",
        [
            [
                r.site,
                r.start_UTC[5:],
                r.end_UTC[5:],
                f"{r.p_full_given_cross*100:.1f}%",
                f"{r.p_full*100:.2f}%",
            ]
            for r in north.itertuples()
        ],
    )
    + cap(
        "按 Gaia 与 TESS 加权，穿盘概率为 23.06%。完整覆盖均要求两侧各 30 分钟。8 月 7 日合相中心中位数为 01:45 UTC，中央 68% 为 00:20–05:00。补测 RV 后应重算。"
    )
    + box(
        "北站两晚加冷湖两晚，按相同轨道样本合并，至少一次完整覆盖从冷湖单独的 18.73% 增至 18.82%，至少两次从 17.24% 增至 18.27%。增加站点更有助于检验复现性和仪器误差。"
    )
    + cap(
        '台站资料　<a href="https://arxiv.org/abs/2506.08814">SPECULOOS 网络</a> · <a href="https://arxiv.org/abs/2005.02423">SSO 精度</a> · <a href="https://www.eso.org/public/teles-instr/lasilla/trappist/">La Silla</a> · <a href="https://ouca.uca.ma/trappist/index.php">Oukaïmeden</a>。表中为几何预报。两台北站同步覆盖同一合相只计一次。'
    ),
)

style = """
@page{size:A4;margin:0} *{box-sizing:border-box}body{margin:0;color:#17384a;font:15.1px/1.7 Arial,"Noto Sans CJK SC",sans-serif;font-variant-numeric:tabular-nums}
section{width:210mm;height:297mm;position:relative;break-after:page;padding:13mm 16mm}section:last-child{break-after:auto}
header,footer{display:flex;justify-content:space-between;font-size:12px;letter-spacing:.7px;color:#456477}
header{border-top:4px solid #007970;padding-top:10px}header b{color:#007970;letter-spacing:1.3px}
footer{position:absolute;bottom:10mm;left:16mm;right:16mm;border-top:1px solid #b1cbd0;padding-top:8px}
h1{font-size:30px;letter-spacing:-.6px;line-height:1.4;margin:22px 0 11px;color:#112f43}
h2{font-size:18px;color:#005e5c;margin:18px 0 7px;line-height:1.45}
p{margin:11px 0;text-align:justify}.intro{font-size:17px;line-height:1.66;color:#38586b;margin:0 0 14px}
table{font-size:13.4px;width:100%;border-collapse:collapse;line-height:1.5;margin:10px 0}
td,th{text-align:left;padding:7px 8px;border-bottom:1px solid #dce6e9}
th{font-weight:600;color:white;background:#163d52}tr:nth-child(odd) td{background:#f1f6f6}
a{color:#006b6c;text-decoration:none}svg{width:100%;height:auto;display:block;margin:10px auto 6px}
.cap{font-size:12.9px;line-height:1.62;color:#4a6879;margin:7px 0 9px}
aside{border-left:3px solid #007970;background:#e9f5f2;padding:12px 15px;margin:14px 0 10px;font-size:14.6px;line-height:1.66}
section:first-child p{font-size:16.2px;line-height:1.85}
section:nth-child(4) td{padding:5px 8px}
section:nth-child(5) svg{width:82%}
section:nth-child(n+3) td,section:nth-child(n+3) th{padding:5px 7px}
section:nth-child(n+3) h2{margin:13px 0 6px}
section:nth-child(n+3) p{margin:8px 0;line-height:1.62}
section:nth-child(n+3) aside{padding:9px 13px;margin:10px 0 8px}
section:nth-child(4) svg{width:94%}
section:nth-child(n+6) td,section:nth-child(n+6) th{padding:4px 6px}
section:nth-child(n+6) p{font-size:14.7px;line-height:1.56}
"""


def build():
    return HTML(
        string='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>Gaia DR4 自透镜候选体 · 观测与检验</title><style>'
        + style
        + "</style>"
        + "".join(pages)
        + "</html>"
    ).render()


if __name__ == "__main__":
    doc = build()
    assert len(doc.pages) == 7
    for p in doc.pages:
        blocks = {
            b.element_tag: b
            for b in p._page_box.descendants()
            if b.element_tag in ("main", "footer")
            and b.__class__.__name__ in ("BlockBox", "AbsolutePlaceholder")
        }
        b = blocks["main"]
        print("main bottom", b.position_y + b.height)
    doc.write_pdf(D / "Gaia_SL_Followup_CN.pdf")
