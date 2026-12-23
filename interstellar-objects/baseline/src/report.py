"""Generate the Chinese PDF, with observed-source figures from the saved tables."""

import base64, io, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from weasyprint import HTML

ROOT = Path(__file__).resolve().parents[1]
r = ROOT / "results"
z = pd.read_csv(r / "screening.csv")
aa = z[z.flag.str.endswith("ALERT")]
a2 = aa[aa.n_sm == 2]
a3 = aa[aa.n_sm == 3]
j = pd.read_csv(r / "joint.csv")
scan = pd.read_csv(r / "actual_scan.csv").set_index("wid")
assert len(aa) == 40 and aa.n_fixed.gt(0).all() and len(scan) == 35
navy = "#102e48"
teal = "#007973"
gold = "#b85628"
blue = "#3e69a7"
grey = "#557185"
mpl.rcParams.update(
    {
        "font.sans-serif": ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"],
        "font.size": 9.2,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bbccd3",
        "axes.axisbelow": True,
        "xtick.color": grey,
        "ytick.color": grey,
        "legend.frameon": False,
        "axes.unicode_minus": False,
    }
)


def png(fig):
    b = io.BytesIO()
    fig.savefig(b, format="png", dpi=215, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return (
        '<img src="data:image/png;base64,'
        + base64.b64encode(b.getvalue()).decode()
        + '">'
    )


def priorplot():
    fig, ax = plt.subplots(figsize=(7.3, 2.18))
    for sd, col in [(12, teal), (25, blue), (40, gold)]:
        v = np.sort(z[z.n_sm == 2]["Ppos" + str(sd)])
        ax.step(
            v,
            np.arange(1, len(v) + 1) / len(v),
            color=col,
            lw=1.8,
            label=f"{sd} km/s    中位数 {np.median(v):.3f}",
        )
        ax.scatter(np.median(v), 0.5, s=23, color=col, zorder=3)
    ax.axhline(0.5, color="#b9c5c9", linestyle="--", lw=0.8)
    ax.set(
        xlim=(0, 1.005),
        ylim=(0, 1.02),
        xlabel="瞬时日心能量为正的条件概率",
        ylabel="累计源比例",
    )
    ax.grid(alpha=0.2)
    ax.legend(loc="lower right", fontsize=8.6)
    return png(fig)


def motionplot():
    fig, ax = plt.subplots(figsize=(7.2, 2.88))
    for a, col, m, l in [
        (z[z.n_sm >= 4], teal, "o", "至少四次过境"),
        (a3, gold, "D", "三次过境异常"),
        (a2, blue, "^", "两次过境异常"),
    ]:
        ax.scatter(
            a.max_abs_static,
            a.max_abs_chain,
            color=col,
            edgecolor="white",
            lw=0.55,
            s=31,
            label=f"{l}  ({a.n_slope.count()})",
            marker=m,
            alpha=0.95,
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set(
        xlim=(0.0009, 105),
        ylim=(0.055, 17),
        xlabel="过境内沿扫描方向的运动显著性  |斜率| / σ",
        ylabel="与跨过境平均速度的偏差  / σ",
    )
    ax.set_xticks(
        [0.001, 0.01, 0.1, 1, 3, 10, 100],
        ["0.001", "0.01", "0.1", "1", "3", "10", "100"],
    )
    ax.set_yticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    ax.axvline(3, color=grey, linestyle="--", lw=0.85)
    ax.axhline(3, color=grey, linestyle="--", lw=0.85)
    ax.grid(alpha=0.18)
    ax.legend(loc="lower left", fontsize=8.3)
    return png(fig)


def scanplot():
    fig, ax = plt.subplots(figsize=(7.1, 1.85))
    for s, c, lab in [
        ("1I", teal, "1I   视星等模型"),
        ("2I", blue, "2I   彗星总星等模型"),
    ]:
        b = scan[scan.name == s]
        ax.scatter(
            b.model_mag,
            b.nearest_as,
            s=29,
            color=c,
            alpha=0.86,
            label=lab,
            edgecolors="white",
            linewidths=0.4,
        )
    ax.axhline(5, color=gold, linestyle="--", lw=0.9, label="5″ 匹配半径")
    ax.set(
        xlim=(16, 29.2),
        ylim=(0, scan.nearest_as.max() * 1.1),
        xlabel="Horizons 模型星等（数值越小越亮）",
        ylabel="最近星载探测距离 / 角秒",
    )
    ax.grid(alpha=0.18)
    ax.legend(loc="upper center", ncol=3, fontsize=8.0, bbox_to_anchor=(0.5, 1.2))
    return png(fig)


def tab(head, rows, cl=""):
    return (
        '<table class="'
        + cl
        + '"><thead><tr>'
        + "".join("<th>" + str(h) + "</th>" for h in head)
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join("<td>" + str(v) + "</td>" for v in row) + "</tr>"
            for row in rows
        )
        + "</tbody></table>"
    )


def box(h, s):
    return f"<aside><b>{h}</b><div>{s}</div></aside>"


def section(i, k, title, content, lead=""):
    return f"""<section><header><span>GAIA DR4  &nbsp; / &nbsp;  SOLAR SYSTEM</span><span>星际天体搜寻 &nbsp; · &nbsp; 2026.12.23</span></header>
    <div class="kicker">{i:02} &nbsp; / &nbsp; {k}</div><h1>{title}</h1><div class="lead">{lead}</div>{content}
    <footer><span>ESA Gaia / DPAC  &nbsp; · &nbsp;  JPL Horizons  &nbsp; · &nbsp;  MPC  &nbsp; · &nbsp;  PS1  &nbsp; · &nbsp;  ZTF</span><span>{i:02} &nbsp; / &nbsp; 07</span></footer></section>"""


style = """@page{size:A4;margin:0} *{box-sizing:border-box}body{margin:0;color:#17344b;font:10.4pt/1.64 "Noto Sans CJK SC",sans-serif;font-variant-numeric:tabular-nums}section{position:relative;height:297mm;break-after:page;padding:13mm 18mm 16mm}section:last-child{break-after:auto}header,footer{display:flex;justify-content:space-between;align-items:center;color:#597185;font-size:8.1pt;letter-spacing:.18pt}header{border-bottom:1.25pt solid #143a53;padding-bottom:2.9mm}header span:first-child{font:700 9.2pt "DejaVu Sans";letter-spacing:1.1pt;color:#0b4b60}footer{position:absolute;bottom:9mm;left:18mm;right:18mm;padding-top:2.7mm;border-top:.6pt solid #b6cbd0;font-size:8pt}.kicker{color:#007973;font-size:9.6pt;font-weight:700;letter-spacing:1pt;margin:6mm 0 1.6mm}h1{font-size:21pt;line-height:1.34;margin:0 0 3mm;color:#102e48;letter-spacing:-.3pt}.lead{font-size:11.4pt;line-height:1.66;color:#34576c;margin:0 0 4.5mm}h2{color:#123b53;font-size:12.8pt;line-height:1.45;margin:5mm 0 1.5mm}p{margin:1.8mm 0 2.2mm}b,strong{color:#10455b}table{border-collapse:collapse;width:100%;font-size:9.5pt;line-height:1.44;margin:2.3mm 0 2.1mm}th,td{padding:1.65mm 1.8mm;text-align:right;border-bottom:.5pt solid #dae5e8}th:first-child,td:first-child{text-align:left}th{color:white;background:#17445a;font-weight:500}tr:nth-child(even){background:#f0f6f6}table.compact{font-size:9pt}table.compact td,table.compact th{padding:1.18mm 1.55mm}table.l td,table.l th{text-align:left}table.sum tbody tr:last-child{font-weight:bold;background:#e4f2f0}aside{padding:3.3mm 4mm;margin:4.3mm 0 2.4mm;border-left:3pt solid #007973;background:#edf6f4;font-size:10pt;line-height:1.58}aside b{font-size:10.8pt;color:#006b65}aside div{margin-top:1mm}img{display:block;width:100%;margin:3mm auto 1.6mm}small,.cap{display:block;font-size:8.8pt;color:#506c7f;line-height:1.56;margin:1mm 0 2.5mm}a{color:#006d6b;text-decoration:underline} .stats{display:flex;gap:3mm;margin:3mm 0 5mm}.stats div{width:33%;border-top:1.2pt solid #007973;background:#edf5f5;padding:2mm 3mm 3mm;color:#386075;font-size:9.3pt}.stats strong{display:block;font:700 21pt "DejaVu Sans";color:#006e67;margin-bottom:.8mm} .eq{padding:2mm 4mm;font:10.6pt/1.7 "DejaVu Sans";text-align:center;background:#f2f5f7;color:#153d57} .ref{font-size:9.15pt;line-height:1.48}.ref p{margin:1.9mm 0}code{font-family:"DejaVu Sans Mono";font-size:8.6pt}.small p{font-size:10pt}.tight{font-size:9.7pt}.tight h2{margin-top:3.5mm}"""
pages = []
strata = []
for n, g in z.groupby(z.n_sm.clip(upper=4)):
    ok = (g.dof > 0) & (g.chi2 < 3 * g.dof)
    strata.append(
        [
            ["两次", "三次", "四次及以上"][n - 2],
            f"{len(g):,}",
            (g.dof <= 0).sum(),
            ((~ok) & (g.dof > 0)).sum(),
            ok.sum(),
            (ok & (g.dchi_bound > 9)).sum(),
        ]
    )
pages.append(
    section(
        1,
        "主要结果",
        "Gaia DR4 未识别移动源中的星际天体搜寻",
        """
<div class="stats"><div><strong>1,957</strong>逐源核验并计算短弧解</div><div><strong>40</strong>初筛偏向正能的轨迹</div><div><strong>0</strong>复核后保留的可靠候选</div></div>
<h2>哪些轨迹值得进一步检查</h2>
"""
        + tab(
            [
                "合并后过境数",
                "源数",
                "自由度不足",
                "拟合差",
                "通过拟合",
                "其中正能异常",
            ],
            strata + [["合计", "1,957", "365", "1,043", "549", "40"]],
            "sum",
        )
        + """
<small>拟合通过要求自由度 ν &gt; 0 且 χ² / ν &lt; 3。正能异常另要求束缚轨道最佳解比全域最佳解的 χ² 高出 9 以上。最后一列已包含在“通过拟合”中。</small>
<h2>三条观测证据</h2>
<p><b>过境内的运动没有支持最显著的短弧。</b>24 组三次过境异常中，20 组能测出至少一次沿扫描方向的速度，全部与零运动相容。作为对照，76 个至少四次过境的源均测到显著运动，其中没有一条轨迹需要正能解。</p>
<p><b>地面资料给出 8 组可能的关联。</b>其中两组来自 MPC 的孤立短弧文件 ITF。加入地面测量后，这两组的日心半长轴约为 3.14 和 2.24 au。8 组的最佳解均为束缚轨道，身份仍需核实。</p>
<p><b>没有找到可信的 1I 或 2I 历史探测。</b>利用真实星载记录核验了 35 个可能覆盖目标位置的窗口。1I 最近的星载记录与星历相距 6.94″。2I 附近 5″ 内有 4 个探测点，均可在其他扫描中找到同位置的背景源。</p>
"""
        + box(
            "结论适用的范围",
            "仍有 1,408 个源因自由度不足或模型拟合差而无法可靠判定，其中可能包括错连、异常测量或现有模型未覆盖的真实移动源。没有标定从星载检测到轨迹关联的完整选择函数，无法据此推导星际天体的空间密度上限。",
        ),
        "40 条初筛轨迹都至少有一个位置出现固定源污染证据。目前没有足以支持星际来历的轨迹，也没有在公开记录中确认 1I 或 2I。",
    )
)
pages.append(
    section(
        2,
        "数据与轨道模型",
        "用逐 CCD 位置约束短弧轨道",
        """
<h2>从 3,670 次标准过境补到 4,509 次</h2>
<p>按 <code>sso_source.type = 5</code> 取出全部 1,957 个源，再从 20 个分区提取 20,909 条不同的 CCD 记录。每个源的行数与源表一致。标准表中有 720 个源只有一次过境，无法单独约束轨道。</p>
<p>以 <code>transit_id</code> 连接星载小天体表，核对源号与星载分组一一对应，再取回同组中未进入标准表的 839 次过境。每次使用一个低精度天区测绘器位置（SM），另保留 13,023 个质量标志合格的天测 CCD 位置（AF）。其中 1,439 个来自次级质量过境，方差乘 9。169 个源仅余 SM 位置。</p>
"""
        + box(
            "测光数据的独立性",
            "标准小天体表的 G、BP、RP 在同一次过境的 CCD 行中重复。按过境去重后，分别有 2,072、317、692 个有效值。1,218 个源有 G，过境中位数为 20.39 等。星载近似 G 单列保存。测光用于核验亮度，未作为天测似然中的独立位置或逐 CCD 光变。",
        )
        + """
"""
        + tab(
            ["数据范围", "一次过境", "两次过境", "至少三次", "合计"],
            [
                ["标准表源数", "720", "981", "256", "1,957"],
                ["补入星载位置后的源数", "0", "1,592", "365", "1,957"],
            ],
            "compact",
        )
        + """
<h2>贝叶斯边缘化与轨道能量</h2>
<p>把 TCB 接收时刻转为 TDB，按 JPL 星历插值得到 Gaia 日心位置。以弧段中间时刻为参考，对观测者到目标的距离 ρ 采用对数均匀先验（0.05 至 8 au），相对径向速度在 ±100 km/s 内均匀取值。每格迭代修正两个切向位置和两个角速度，并用局部高斯近似边缘化。</p>
<div class="eq">E₂ = 2ε = |v|² − 2 GM / r &nbsp;&nbsp;&nbsp;·&nbsp;&nbsp;&nbsp; P₊ = P(E₂ &gt; 0 | D, model)</div>
<p>上式中 M 表示太阳质量，D 表示位置数据。轨道初筛采用太阳引力的四阶局部展开及迭代光行时。网格权重包含似然、切向正规矩阵行列式的负二分之一次幂、网格面积和日心速度的高斯权重。瞬时日心能量为正只说明该模型下的局部状态，星际来历还需要可靠弧段及入境太阳系质心轨道。</p>
<small>天测误差按 α*、δ 协方差旋转至切平面。单 CCD 协方差近似取 C随机 + n × [C系统 + (3 mas)² I]，n 为该过境合格 CCD 数，SM 每轴取 150 mas。此近似限制同过境平均值精度，未完整建模跨 CCD 和 SM–AF 的相关误差。</small>
""",
        "先检验这些位置能否属于同一个移动点源，再衡量数据对束缚轨道的排斥程度。两个问题都需要回答。",
    )
)
pages.append(
    section(
        3,
        "轨道判据与稳健性",
        "两次过境对速度先验很敏感",
        priorplot()
        + """
<small>图 1　1,592 条双过境短弧的累计分布，含自由度不足和拟合差的源，仅用来展示先验敏感度。圆点为中位数。三条曲线采用同一批位置和误差模型。</small>
<h2>用拟合质量和束缚解交叉筛选</h2>
<p>首先要求 ν = 2 ×（SM 数 + 合格 AF 数）− 6 为正，且最小 χ² / ν 小于 3。然后在同一网格中计算 Δχ² = min χ²<sub>束缚</sub> − min χ²<sub>全部</sub>。把 Δχ² &gt; 9 作为复查门槛。这一经验值没有按多重检验或轨道边界校准，不能换算为发现显著性。</p>
"""
        + tab(
            ["检验", "实测结果", "解读"],
            [
                ["加密积分网格", "|ΔP₊| 中位数 0.00068", "3 个源的变化超过 0.05"],
                [
                    "剔除次级 AF，SM 改为 220 mas",
                    "16 组中 10 组、24 组中 20 组仍通过",
                    "改变权重仍会留下错连",
                ],
                ["四次及以上过境", "最大 Δχ² 为 0.473", "76 个源均容许束缚解"],
                ["最长观测弧", "40 次过境，138.11 小时", "多体拟合给出 a = 3.079 au"],
            ],
            "compact l",
        )
        + """
<p>主计算网格为 88 × 80，短弧最多计算 10 层，超过一天的弧段最多 15 层。以 48 × 40 初始网格独立复算。最长弧源 −4163570574 包含 247 个可用 AF 位置，拟合所得观测者距离中位数为 1.239 au。</p>
"""
        + box(
            "为何需要独立的背景源检验",
            "−4164961275 的 Δχ² 达 173.5，三种速度权重都给出接近 1 的 P₊。然而三个位置分别有 41、57、25 次 Pan-STARRS 探测，距离仅为 0.117″、0.059″、0.084″。如果强制三颗背景星共用一条轨道，得到的高概率会严重误导判断。",
        ),
        "把日心速度高斯权重的尺度从 12 提高到 40 km/s，双过境样本的正能概率中位数从 0.110 升到 0.629。P₊ 不能用作星际天体的分类概率。",
    )
)
pages.append(
    section(
        4,
        "背景源复核",
        "40 组异常均有固定源污染证据",
        motionplot()
        + """
<small>图 2　每个源分别取两项统计量在合格过境中的最大绝对值，虚线为 3σ。要求单次过境有至少 3 个合格 AF 位置、跨度至少 9 秒且过境标志为 1。两个最大值可以来自不同过境。</small>
<h2>逐 CCD 运动检验</h2>
<p>将每次过境的位置投影至沿扫描方向（AL），拟合线性速度。24 组三过境异常有 20 组可测，均未显示超过 3σ 的运动，16 组与跨过境平均速度相差超过 3σ。16 组双过境异常有 13 组可测，13 组均有此差异。曲线运动和极短时间跨度会影响该统计量，因此还需检验固定源。</p>
<h2>回到每个位置检查其他时刻</h2>
<p>在原始扫描组的其他过境里，104 个位置有 59 个在 0.5″ 内再次出现。将位置沿 16 个方向分别平移 10″、20″ 和 30″，仅 21 / 4,992 次命中（0.42%）。偏移样本有相关性，这个比例只描述局部偶合水平。</p>
<p>再与 Pan-STARRS DR2 平均位置表比对，要求距离小于 0.5″ 且探测至少 5 次。两种检验的并集覆盖 39 组。两条缺少同组 Gaia 重复证据的三过境异常 −4158087284 和 −4156826224 均有多次 PS1 探测，最近的合格匹配分别相距 0.087″ 和 0.038″。</p>
"""
        + box(
            "最后一组 −4167726639",
            "另选 12 个远离原弧段的扫描窗口，第一处位置在 9 次独立过境中再次出现，角距 0.015″ 至 0.118″。同一位置的 AL 速度为 −0.022 ± 0.892 mas/s，跨过境预测为 −4.949 mas/s。最终共有 85 / 104 个位置出现固定源证据，覆盖全部 40 组。",
        ),
        "位置重复和过境内速度提供了两种检验。即使改用多体积分，24 组三过境异常的局部最佳解仍全部为正能。改变动力学模型无法纠正错误的观测关联。",
    )
)
links = (
    j[j.n_ground > 0]
    .merge(z[["source_id", "tag", "cat"]], on="source_id")
    .sort_values(
        ["cat", "source_id"],
        key=lambda c: (
            c.map({"itf": 0, "UnnObs": 1, "CmtObs": 2}) if c.name == "cat" else c
        ),
    )
)
rows = [
    [
        str(g.source_id),
        g.cat.upper() if g.cat == "itf" else g.cat,
        g.tag,
        g.n_ground,
        f"{g.sma_au:.3f}",
        f"{g.E2:.1f}",
        f"{g.ground_rms_arcsec:.3f}",
    ]
    for g in links.itertuples()
]
pages.append(
    section(
        5,
        "MPC 与地面巡天",
        "两组 ITF 短弧支持束缚轨道",
        """
<p>读取 MPC ITF 8,940,914 行、未编号小行星观测 UnnObs 25,956,436 行和彗星观测 CmtObs 1,617,288 行。以首个 Gaia 位置为起点，按线性角速度在前后 4 天内预选半径约 6° 的地面位置。同站、同标记、同 UTC 日至少 2 点且相隔至少 3 分钟，才进入轨道拟合。</p>
"""
        + tab(
            ["Gaia 源号", "档案", "地面标记", "点数", "a / au", "2ε", "RMS / ″"],
            rows,
            "compact",
        )
        + """
<small>2ε 的单位为 km²/s²，RMS 为地面二维残差均方根。标记沿用 MPC 文件。K12BJ3T 对应两条 Gaia 记录，故 8 组关联只有 7 个不同标记，点数按关联逐行计。所有身份均待独立确认。</small>
<h2>两组孤立短弧的细节</h2>
<p><b>P10HVTu</b> 由 F51（Pan-STARRS 1）在 47.7 分钟内取得 4 点。<b>C15X2D2</b> 由 G96（Mt. Lemmon）在 15.3 分钟内取得 3 点。两组局部协方差近似给出的 2ε 的 95% 区间分别是 [−287.3, −276.0] 和 [−396.1, −394.8] km²/s²，条件是地面关联成立。</p>
<p>地面每轴取 0.8″，依据站码计算站心位置，UT1 近似 UTC。对每个源合并通过的短弧，用 JPL DE440s 太阳及八大行星系统质心位置，进行牛顿多体积分、光行时迭代和六维微分改正。区间取自 20,000 个局部高斯样本，不涵盖错误关联和远端解。</p>
<h2>错位对照与地面单帧复查</h2>
<p>每条待验短弧沿切平面两轴平移 ±120″，共 22,472 次拟合，11 次通过，均为 UnnObs，其中 9 次集中于 −4168775034。ITF 的 2,468 次对照均未通过。这些试验不足以给出全局误报率。</p>
<p>对时间合适的 7 组三过境异常查 ZTF 前后 4 天。1,686 条象限记录中，3 组的名义轨迹落在 16 帧上。逐一核对 PSF 星表，最近点为 6.15″。极限星等为 18.83 至 20.19，无法排除更暗的目标或偏离名义轨迹的解。</p>
""",
        "378 个 Gaia 源产生 5,618 组待验地面短弧。ITF、UnnObs 和 CmtObs 分别有 2、6、16 组通过拟合门槛，合并后涉及 8 个 Gaia 源。",
    )
)
idx = [6, 23, 25, 27, 28, 38, 39, 40, 41, 42, 43, 45]
mrows = []
for i in idx:
    h = scan.loc[i]
    mrows.append(
        [
            h["name"],
            h.nominal_utc[:10],
            h.nominal_utc[11:19],
            h.fitted_ref_utc[11:19],
            f"{h.model_mag:.2f}",
            f"{h.nearest_as:.2f}",
        ]
    )
pages.append(
    section(
        6,
        "星历回溯",
        "1I 和 2I 的可能过境与实际探测",
        """
<div class="tight"><p>以 Gaia 航天器（−139479）为观测者，使用 JPL Horizons 的 1I 解 #16 和 2I 解 #54。按天检查 2014 年 7 月至 2020 年 1 月，再加密 1I 的 2017 年 6 月至 2018 年 3 月（30 分钟）及 2I 的 2018 年 10 月至 2020 年 1 月（1 小时）。加密范围之外逐日模型最亮分别为 26.88 和 22.95 等。</p>
<p>用 10 秒采样的指令扫描定律和跨扫描偏距 ±0.53° 找到 14 + 32 个宽窗口。检查同视场前后 116 秒的 1,953,412 条非虚拟星载记录。11 + 24 个窗口在星历两侧均有实际探测。在目标周围 10′ 内，以 40,782 条记录拟合局部时间与二维天区位置的关系，并按每个探测的实际参考时刻重算角距。</p></div>
"""
        + tab(
            [
                "目标",
                "日期（UTC）",
                "指令中心",
                "局部参考时刻",
                "模型星等",
                "最近点 / ″",
            ],
            mrows,
            "compact",
        )
        + """
<small>节选 1I 最亮窗口、2I 距离小于 5″ 的窗口及有覆盖且彗星总星等亮于 19 的窗口。时间显示到整秒，未四舍五入。局部参考时刻来自星载记录的时间与位置拟合，不代表目标实际被记录。与指令中心约 29 秒的差别包含焦面参考位置的不同。</small>
<h2>最近的记录为何被排除</h2>
<p><b>1I / ʻOumuamua</b>　10 月 7 日沿扫描角速度约 87 mas/s，星历模型约 22.90 等。最近点相距 6.94″，其 0.174″ 内有一颗 PS1 探测 67 次的源。当时 JPL 给出的两轴形式 3σ 约 3.94″ 和 1.22″，向观测弧外回推还受非引力模型影响。</p>
<p><b>2I / Borisov</b>　2019 年 1 月的四个近邻均在其他扫描中重现，且 PS1 对应源各有 43 至 68 次探测，距离为 0.014″ 至 0.089″。亮于 19 等的 7 个核验窗口内，最近点仍相距 12.21″。总彗星星等包含彗发，不能直接换算为 Gaia 点源窗口内的 G 星等。</p>
""",
        "Gaia 有机会扫过目标位置，但现有星载记录里没有可信对应点。下表区分指令中心时刻与邻近实测源推算的目标参考时刻。",
    )
)


def link(url, name):
    return f'<a href="{url}">{name}</a>'


groot = "https://gea.esac.esa.int/archive/documentation/GDR4/"
pages.append(
    section(
        7,
        "核验与复现",
        "如何解读未检出结果",
        scanplot()
        + """
<small>图 3　每个点代表一个有局部覆盖证据的窗口。星等来自 JPL 模型，纵轴来自实测星载日志。另查小天体专用星载表，1I、2I 的最小角距分别为 266.68″ 和 44.62″。</small>
<h2>优先开展的后续检验</h2>
<p><b>第一步，量化误关联。</b>对 1,043 组拟合差的短弧，分别比较单一运动源、多个固定源和混合关联模型。先检查有显著过境内运动的测点，再尝试重新连接。对 365 组自由度不足的短弧，补充独立观测比收紧速度先验更有价值。</p>
<p><b>第二步，验证地面身份。</b>优先检查 F51 和 G96 原始影像、MPC 更新记录及已编号轨道。当前没有遍历完整已编号观测档案，也未对 ZTF 做像素级叠加或搜索全部后验轨迹。近距离、高角速度及强弯曲轨道可能落在地面预选范围外。</p>
<p><b>第三步，建立检出效率。</b>在真实扫描时刻和背景中注入不同大小、速度、方向和彗发模型的目标，模拟星载触发、窗口丢失、轨迹关联与质量筛选。指令扫描与局部星载时序无法完整还原逐 CCD 姿态、坏列和分窗决策。未被星载触发的目标通常不会留下可查的独立记录。</p>
<h2>数据来源与文件索引</h2>
<div class="ref">
<p>01　ESA Gaia / DPAC　"""
        + link("https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/", "DR4 批量数据")
        + "　"
        + link(
            groot
            + "Gaia_archive/chap_datamodel/sec_dm_solar_system/ssec_dm_sso_observation.html",
            "SSO 观测字段",
        )
        + "　"
        + link(
            groot
            + "Gaia_archive/chap_datamodel/sec_dm_auxiliary/ssec_dm_commanded_scan_law.html",
            "指令扫描定律",
        )
        + """。逐 CCD 原始行见 <code>data/ccd.parquet</code>，逐过境测光见 <code>data/transits.csv</code>。</p>
<p>02　NASA / JPL　"""
        + link("https://ssd.jpl.nasa.gov/horizons/", "Horizons")
        + " 和 "
        + link("https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp", "DE440s")
        + """。星历请求保存在 <code>queries/</code>，窗口及实测时序见 <code>coverage.csv</code> 与 <code>actual_scan.csv</code>。星载记录见 <code>data/af_windows.parquet</code>。</p>
<p>03　Minor Planet Center　"""
        + link("https://data.minorplanetcenter.net/iau/ITF/itf.txt.gz", "ITF")
        + "、"
        + link(
            "https://data.minorplanetcenter.net/iau/ECS/MPCAT-OBS/MPCAT-OBS.html",
            "MPCAT-OBS",
        )
        + """。地面配对、联合拟合与错位结果分别见 <code>ground_test.csv</code>、<code>joint.csv</code>、<code>offset_controls.csv.gz</code>。</p>
<p>04　"""
        + link(
            "https://catalogs.mast.stsci.edu/panstarrs/", "STScI / MAST Pan-STARRS DR2"
        )
        + " 与 "
        + link("https://irsa.ipac.caltech.edu/ibe/", "NASA / IPAC IRSA ZTF")
        + """。逐源总表见 <code>screening.csv</code>，40 组初筛异常与 104 个位置的证据见 <code>alerts_review.csv</code> 和 <code>background_review.csv</code>。</p></div>
""",
        "现有结论限于发布样本、采用的先验和已核验的窗口。要将未检出转化为种群约束，还需要端到端的注入恢复。",
    )
)
html = (
    '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>Gaia DR4 未识别移动源中的星际天体搜寻</title><style>'
    + style
    + "</style></head><body>"
    + "".join(pages)
    + "</body></html>"
)
doc = HTML(string=html).render()
print("Pages", len(doc.pages))
doc.write_pdf(sys.argv[1] if len(sys.argv) > 1 else ROOT / "Gaia_DR4_ISO_CN.pdf")
