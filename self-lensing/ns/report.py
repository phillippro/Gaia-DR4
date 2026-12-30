"""Build the Chinese research note with WeasyPrint and Noto Sans CJK SC."""

from pathlib import Path
import pandas as pd
import numpy as np
from weasyprint import HTML

P = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(P / (name + ".csv"))


def table(head, rows):
    def cells(r, t):
        return "<tr>" + "".join(f"<{t}>{v}</{t}>" for v in r) + "</tr>"

    return (
        "<table>"
        + cells(head.split("|"), "th")
        + "".join(cells(row, "td") for row in rows)
        + "</table>"
    )


ink = "#123047"
teal = "#00786f"
rust = "#b04427"
muted = "#516979"


def start(h):
    return f'<svg viewBox="0 0 680 {h}" xmlns="http://www.w3.org/2000/svg">'


def txt(x, y, t, sz=13, col=muted, an="middle", b=400):
    return f'<text x="{x}" y="{y}" text-anchor="{an}" fill="{col}" font-weight="{b}" font-size="{sz}">{t}</text>'


def line(x, y, a, b, c="#cedbe0", w=1):
    return (
        f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{w}"/>'
    )


def dot(x, y, c=teal, r=4):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>'


def flash():
    d = read("results/flash_ccd")
    x = lambda t: 58 + t * 14.6
    y = lambda a: 179 - 3.6 * a
    s = start(253)
    for a in [-10, 0, 10, 20, 30, 40]:
        s += line(58, y(a), 643, y(a), muted if a == 0 else "#d7e2e4") + txt(
            47, y(a) + 5, str(a) + "%", 12, muted, "end"
        )
    for t in range(0, 41, 5):
        s += txt(x(t), 235, t, 12)
    s += txt(346, 252, "距第一块 AF CCD 的时间（秒）")
    s += line(58, y(1.337), 643, y(1.337), teal, 2) + txt(
        635, y(1.337) - 9, "命中抽样的最大预测峰值 1.34%", 12, teal, "end"
    )
    last = None
    for r in d.itertuples():
        xx = x(r.dt_s)
        yy = y(r.ppm / 1e4)
        if last:
            s += line(*last, xx, yy, rust, 2)
        s += dot(xx, yy, rust, 4.3)
        last = xx, yy
    return s + "</svg>"


def band():
    d = read("tic/results/visits").query("run=='refit'")
    s = start(152)
    x = lambda v: 353 + v * 0.046
    for k in range(-6000, 6001, 2000):
        s += line(x(k), 5, x(k), 122, muted if not k else "#d3e0e5") + txt(
            x(k), 142, k, 12
        )
    for r, y in zip(d.itertuples(), [22, 63, 104]):
        l, h = x(r.delta_ppm - r.formal_ppm), x(r.delta_ppm + r.formal_ppm)
        s += (
            txt(14, y + 5, r.band.upper(), 14, ink, "start", 700)
            + line(l, y, h, y, teal, 2.4)
            + line(l, y - 6, l, y + 6, teal, 2)
            + line(h, y - 6, h, y + 6, teal, 2)
            + dot(x(r.delta_ppm), y, teal, 5)
        )
    return s + txt(674, 142, "ppm", 12, muted, "end") + "</svg>"


def asas():
    d = read("ground/B1_scale")
    x = lambda a: 181 + a * 0.0317
    s = start(198)
    for q in [0, 3000, 6000, 9000, 12000, 15000]:
        s += line(x(q), 5, x(q), 159) + txt(x(q), 177, f"{q:,}", 12)
    for r, y, l in zip(
        d.itertuples(),
        [23, 62, 101, 140],
        [
            "ASAS-SN 日分组重采样",
            "白矮星物理模型",
            "同轨道去除遮挡",
            "TESS 自由振幅模型",
        ],
    ):
        c = rust if y == 23 else teal
        s += (
            txt(1, y + 5, l, 13, ink, "start")
            + line(x(r.q025), y, x(r.q975), y, c, 1.5)
            + line(x(r.q16), y, x(r.q84), y, c, 5)
            + dot(x(r.q50), y, c, 5)
        )
    return s + txt(410, 197, "同一模板的增亮系数（ppm）") + "</svg>"


def injection():
    d = read("results/paired").groupby("mode").sum(numeric_only=True)
    s = start(186)
    for q in range(0, 7):
        s += line(97 + 86 * q, 12, 97 + 86 * q, 151) + txt(
            97 + 86 * q, 174, str(q) + "%", 12
        )
    for key, y, label in [("G", 26, "Gaia"), ("T", 77, "TESS"), ("GT", 128, "联合")]:
        s += txt(6, y + 9, label, 14, ink, "start", 700)
        for m, j, c in [("rec_phys", 0, teal), ("rec_twice", 17, "#789bb6")]:
            a = d.loc[key, m] / d.loc[key, "n_inj"] * 100
            s += line(97, y + j, 97 + 86 * a, y + j, c, 11) + txt(
                105 + 86 * a, y + j + 4, f"{a:.2f}%", 12, c, "start", 700
            )
    return s + "</svg>"


def timeline():
    d = read("tic/results/nights").sort_values("p_full_TESS", ascending=False).head(5)
    s = start(180)
    for k in range(0, 21, 5):
        s += line(116 + k * 24, 4, 116 + k * 24, 154) + txt(
            116 + k * 24, 174, f"{k}%", 12
        )
    for r, y in zip(d.itertuples(), range(18, 155, 31)):
        h = 116 + r.p_full_TESS * 2400
        s += (
            txt(0, y + 4, r.start_CST[:10], 13, ink, "start")
            + line(116, y, h, y, teal, 11)
            + txt(h + 9, y + 4, f"{100*r.p_full_TESS:.2f}%", 13, teal, "start")
        )
    return s + "</svg>"


def caption(t):
    return '<div class="caption">' + t + "</div>"


def note(t):
    return '<div class="note">' + t + "</div>"


def kpi(pairs):
    return (
        '<div class="kpi">'
        + "".join(f"<div><strong>{v}</strong>{l}</div>" for v, l in pairs)
        + "</div>"
    )


baseurl = "https://github.com/phillippro/Gaia-DR4/tree/main/self-lensing/ns"
pages = []


def add(topic, title, lead, body):
    n = len(pages) + 1
    pages.append(
        f"""<section><header><strong>GAIA DR4　 /　SELF-LENSING</strong><span>{topic}　 ·　 2026.12.30</span></header><main>
    <h1>{title}</h1><p class="lead">{lead}</p>{body}</main>
    <footer><a href="{baseurl}">Gaia-DR4　 /　self-lensing　 /　ns</a><span>观测研究札记　　 {n:02}　 /　07</span></footer></section>"""
    )


add(
    "研究结论",
    "Gaia 看到了中子星自透镜吗？",
    "在 845 个候选系统中，尚无一次 Gaia 增亮能同时通过轨道、三色测光和信号形状检验，并确认透镜为中子星。",
    kpi(
        [
            ("845", "去重后的候选系统"),
            ("78,139", "Gaia 测光过境记录"),
            ("4,632", "有效径向速度历元"),
        ]
    )
    + """
<h2>三条最有用的观测线索</h2>
<p><b>Gaia DR4 6779088904410704000</b>　一次过境的 G 波段比中位数亮 26.35%。沿扫描方向的 9 块 CCD 在约 39 秒内测到剧烈起伏。加密抽样后，能在这一时刻穿盘的轨道预期峰值最多约 1.34%。排除其作为本轨道的可信自透镜事件，保留瞬变性质待查。</p>
<p><b>TIC 52869343</b>　TESS 星历对应的 ASAS-SN 增亮值得独立复测。实测箱形模板系数约 8,981 ppm，相同采样下白矮星模型约 794 ppm。去掉透镜遮挡只能将预期提高到约 819 ppm。Gaia 没有给出显著的独立验证。</p>
<p><b>TIC 119830871</b>　联合天测和径向速度得到伴星质量约 1.30 个太阳质量。最接近合相的 Gaia 过境没有三色同步增亮。若从冷湖跟踪，优先考虑北京时间 2027 年 8 月 17 日晚。</p>
<h2>从轨道筛选到测光证据</h2>"""
    + table(
        "处理阶段|系统数|统计含义",
        [
            ["质量与轨道初筛", "845", "至少一个轨道解落在 1.2–2.5 个太阳质量内"],
            ["初筛出现穿盘轨道", "148", "只需一次抽样命中，包含极低概率尾部"],
            ["存在三色合相窗口", "89", "共 1,476 次不重复的潜在过境"],
            ["复拟合后有穿盘样本", "12", "含初筛之外的 2 个系统"],
        ],
    )
    + note(
        "低检出率限制了结论。对于至少被一个任务采样的模拟脉冲，Gaia 和 TESS 联合只恢复了 77 / 7,229。不能据此推断这批双星中没有中子星。"
    )
    + caption(
        "本报告区分观测、模型推断与模拟。所有样本量均针对文中定义的筛选范围。观测日历采用北京时间。"
    ),
)
add(
    "样本与轨道",
    "从 1,215 组轨道得到 845 颗星",
    "同一颗星可能有不同的轨道与质量估计。按 DR4 source_id 合并，并将不同解作为备选模型。两表共享观测，不能作为相互独立的发现。",
    """
<h2>样本来自哪些星表</h2>
<p>上游样本含 5,807 个经过筛选的暗伴星与补充系统。质量范围采用 Shahaf 等的 1.2–2.5 个太阳质量。NSS 主样本 399 个，补充的天测与单线光谱联合解 1 个，OpenOrbit 815 个，两支交集 370 个。实时复核 GAMS 得到的 400 个质量合格源全部包含在并集中。</p>
<p>至少一个解达到 1.44 个太阳质量的有 373 个，至少一个解位于下方过渡区的有 499 个，其中 27 个跨界。该分界只用于分组。主星质量、可见光通量比、三合星和轨道别名均会改变分类。</p>
<h2>逐历元数据与独立重拟合</h2>"""
    + table(
        "实际数据|记录数|使用方式",
        [
            ["Gaia 沿扫描方向天测", "72,464", "845 个源，按过境合并有效 AF 测量"],
            [
                "Gaia G / BP / RP",
                "77,885 / 70,650 / 68,765",
                "同一过境三色均可用的有 67,567 次",
            ],
            ["Gaia 径向速度", "4,632", "188 个有有效速度，150 个至少有 8 次"],
            ["TESS 初筛", "1,005,092", "96 个源的 164 个扇区记录，另做 QLP 复查"],
        ],
    )
    + """
<p>先对每颗星拟合位置、自行、视差和给定轨道形状的两项投影。对 150 个有足够 RV 的源，再同时拟合天测、轨道与系统速度，分别尝试两种节点。取鲁棒损失较小的局部解，以雅可比矩阵估算局部协方差。星表提供初值和搜索范围。</p>
<p>147 个局部解收敛，103 个通过残差、边界、节点区分与质量一致性检查。各抽取 32,768 条局部轨道，其中 12 个系统有穿盘样本。全部 12 个的伴星质量点估计均低于 1.44 个太阳质量，部分误差区间跨过该值。</p>"""
    + note(
        "对照例　4104688253242092416 的星表暗伴星解预期 RV 半振幅 94.4 km/s，26 个有效速度的标准差仅 4.35 km/s。联合局部解降至约 0.75 个太阳质量，未通过质量一致性筛选。"
    )
    + caption(
        "局部重拟合固定主星质量，忽略光心偏移，未搜索全部周期别名。保留的解用于合相复核。详细筛选及误差项见仓库 refit.py。"
    ),
)
add(
    "Gaia 逐历元检验",
    "一次 26% 的增亮为何被排除",
    "Gaia DR4 6779088904410704000，轨道周期约 799 天。BTJD 288.900289 的一次过境在 G、BP、RP 中都变亮，但时间尺度和幅度与自透镜预期不符。",
    "<h2>同一次过境，9 个依次曝光的 CCD</h2>"
    + flash()
    + caption(
        "各点为 AF 通量相对 G 过境中位数的变化。绿线为两组命中抽样中的最大模型峰值。"
    )
    + """
<p>G、BP、RP 相对各自中位数上升 26.35%、25.52%、10.79%。三个波段曝光存在时间差，变化很快时不能直接解读为颜色变化。全部 9 个 AF 测量都带离群标记，常通量拟合给出 χ² = 6,959，自由度 8。即使舍弃一块 CCD，仍有强烈异常。</p>
<h2>用两组轨道各加密到 200 万次</h2>"""
    + table(
        "轨道来源|穿盘抽样数|命中抽样数¹|命中比例|持续时间中位数",
        [
            ["NSS", "1,803", "8", "0.00040%", "11.49 小时"],
            ["OpenOrbit", "4,172", "10", "0.00050%", "10.33 小时"],
        ],
    )
    + caption("¹ 命中指该时刻落在脉冲内。分母为全部有效抽样，尾部概率只给出数量级。")
    + """
<p>用三个波段标准化残差的最小值衡量共同增亮。循环错位后重搜全部窗口，OpenOrbit 解内 p = 0.034。计入 104 组有窗口的解后不显著。</p>"""
    + note("需用像窗或同期影像进一步区分耀斑、邻源穿越和仪器效应。"),
)
add(
    "独立地面检验",
    "TIC 52869343 的增亮偏强",
    "地面复核覆盖 19 个源，去重后有 105,288 条 ASAS-SN 和 20,923 条 ZTF 测光。采用已有天测、RV 与 TESS 联合星历 B1 时，TIC 52869343 在前合相有正偏离。",
    "<h2>在 ASAS-SN 的真实曝光时刻比较相同统计量</h2>"
    + asas()
    + caption(
        "圆点为中位数，粗线与细线分别为中央 68% 和 95% 区间。橙色来自 10,000 次按日重采样，绿色来自 1,600 条 B1 条件轨道。模型采用原通带的临边昏暗近似，未重新拟合地面通带。"
    )
    + """
<p>10,815 个有效测点中，有 83 个的脉冲覆盖概率至少为 50%，分布在 23 个日分组。实测系数为 8,981 ppm，按日分组的零假设尺度为 2,548 ppm，统计量为 3.52。481 个错相对照均更低，分前后两段的统计量为 2.65 和 2.37。加入两颗同场比较星后为 3.49。</p>
<p>使用本次仅含天测和 RV 的局部星历，统计量降至 2.37，单侧局部 p = 0.0098。按该支路的 12 个系统作保守校正后约为 0.118。不同星历复用了同一组曝光，不能将两项结果合并为独立证据。</p>
<h2>Gaia 有没有独立看到同一个脉冲？</h2>"""
    + table(
        "BTJD|B1 下 G 命中率|G 标准化残差|BP|RP",
        [
            ["239.6150", "93.75%", "−0.34", "+0.89", "+0.49"],
            ["821.2020", "95.13%", "+0.89", "缺测", "+0.82"],
            ["1469.3282", "97.00%", "+0.70", "缺测", "缺测"],
        ],
    )
    + caption(
        "只列 B1 条件命中率超过 90% 的三次过境。B1 已限定穿盘。这些概率不表示真实发生穿盘的概率。"
    )
    + note(
        "地面增亮远大于同采样下的物理模型。建议用南半球高精度多色测光和差分影像排除混光或恒星活动。冷湖中天高度约 18.4°，达不到本次排班门槛。"
    ),
)
add(
    "重点目标",
    "TIC 119830871 没有三色同步增亮",
    "专门重拟合 131 次沿扫描方向天测过境和 56 个 RV 历元。轨道周期为 10.67108 ± 0.00032 天，伴星质量中位数为 1.296 个太阳质量，中央 68% 区间为 1.251–1.340。",
    "<h2>最接近合相的过境相对前一次过境的通量变化</h2>"
    + band()
    + caption(
        "BTJD 441.612148，参照过境早 4.228 小时。误差线为形式误差。G、BP、RP 依次为 −732 ± 643、−774 ± 2,614、+2,567 ± 1,955 ppm。近邻时刻的恒星变化与标定残差仍可能影响差分。"
    )
    + "<h2>加入 TESS 后，穿盘几何受到限制</h2>"
    + table(
        "事件概率|天测 + RV|再加入 TESS|去掉扇区 56",
        [
            ["发生穿盘", "73.94%", "23.06%", "45.90%"],
            ["至少一次 G 过境落入脉冲", "38.00%", "5.68%", "15.17%"],
            ["该次 G 过境落入脉冲", "35.16%", "5.47%", "14.66%"],
        ],
    )
    + """
<p>专门分析采用主星质量 0.84 ± 0.06、半径 0.77 ± 0.035（太阳单位），对天测和 RV 额外噪声采样。60,000 个重要性抽样的有效样本量约 49,143，重采样至 30,000 条。该模型含主星和噪声的不确定性，因此优先使用它安排观测。</p>
<p>使用 TESS 第 16、56 和 83 扇区的五像素孔径和高斯过程白化残差。去掉第 56 扇区后，穿盘概率几乎翻倍。不同孔径和背景处理也会改变权重，23.06% 应视为这一处理方案下的条件值。</p>"""
    + note(
        "在相同质量与几何先验下，点透镜与半径 0.004 个太阳半径的暗白矮星模型的 TESS 边缘似然比为 0.986。两者几乎无法区分。这个比值没有包含两类天体各自的种群先验。"
    )
    + caption(
        "ZTF 与 ASAS-SN 合计 11,825 个有效点，采用原始天测与 RV 星历的地面分日统计量为 0.70，局部 p = 0.234。"
    ),
)
add(
    "注入恢复与假警",
    "弱信号常被真实采样漏掉",
    "在 86 个拥有两套光变且能留出试验轨道的系统中，同一批 7,229 次模拟分别接受 Gaia、TESS 和联合搜索。每条注入轨道至少有一个任务采到预期事件。",
    "<h2>对同一批注入，联合恢复率约为 1.07%</h2>"
    + injection()
    + caption(
        "绿色为点透镜模型振幅，蓝色为两倍振幅。仅有过境但无脉冲覆盖的单项任务仍计入分母。恢复要求最佳模板与注入模板的归一化内积至少为 0.5。"
    )
    + table(
        "搜索数据|零振幅命中|半幅恢复|原幅恢复|两倍恢复|原幅重复恢复",
        [
            ["Gaia", "0", "6", "13", "102", "0 / 527"],
            ["TESS", "2", "6", "45", "384", "23 / 3,533"],
            ["联合", "0", "9", "77", "399", "27 / 4,188"],
        ],
    )
    + """
<p>前四列分母均为 7,229。零振幅命中要求模板吻合，不能用作全局假警率。重复恢复要求至少采到两次合相。同源试验复用噪声。伴星质量 ≥1.44 个太阳质量时，联合原幅恢复仅 1 / 4,912。</p>
<h2>如何检验偶然对齐</h2>
<p>在 115 组有采样的轨道解中，分别循环平移 Gaia 与各 TESS 扇区残差，重搜 3,999 次。要求重复分数 ≥6、校正后 p ≤0.01、正向强于反向、拟合振幅为预报的 0.25–4 倍。没有一组全部通过。</p>"""
    + note(
        "复拟合支路的 TIC 418092669 在 TESS 初始搜索中达到 17.70 分。第 35 扇区命中窗口内 42 次曝光全部带 QLP 4096 标志，背景约为本扇区中位数的 29.7 倍。质量筛选后分数降为 1.88，局部假警率 0.328。"
    )
    + caption(
        "固定孔径和质量掩码。阈值取局部零分布第 99 百分位，单次至少 5 分，重复至少 6 分。"
    ),
)
add(
    "观测安排",
    "冷湖优先跟踪 TIC 119830871",
    "若只安排一晚，建议 2027 年 8 月 17 日 21:57 至 18 日 05:40 连续测光。按加入 TESS 的后验，完整覆盖脉冲并取得两侧基线的概率约为 18.08%。",
    "<h2>完整覆盖概率最高的五个夜晚</h2>"
    + timeline()
    + caption(
        "北京时间，日期取开窗日。分母包括不穿盘的轨道，未计天气、月光、设备可用率和测光检出效率。不同夜晚共享同一组轨道，概率不能直接相加。"
    )
    + table(
        "开窗日|连续可见时段¹|天测 + RV|加入 TESS|用途",
        [
            ["2027-08-17", "21:57–次日 05:40", "25.37%", "18.08%", "单夜首选"],
            ["2027-08-28", "21:39–次日 05:53", "19.68%", "2.42%", "补足相位覆盖"],
            ["2027-09-18", "21:03–次日 05:32", "22.26%", "17.89%", "复测"],
            ["2028-09-15", "21:07–次日 05:41", "46.19%", "8.24%", "扩大时间基线"],
        ],
    )
    + caption(
        "¹ 边界向内取整至分钟。冷湖东经 93.8961°、北纬 38.6068°，海拔 4,200 米。目标高度 ≥30°，太阳高度 ≤−15°，脉冲前后各留 30 分钟。已作质心光行时改正，临近观测时需更新历表。"
    )
    + """
<p>从 2027 年 5 月以后可见的 55 个窗口中枚举 26,235 种三夜组合。若目标是至少一次完整覆盖，选 2027 年 8 月 28 日、9 月 18 日及 2028 年 9 月 15 日，加入 TESS 后联合概率为 22.73%。若要求至少两次，用 8 月 17 日替换 8 月 28 日，概率为 18.08%。</p>
<p>建议先补充 RV 缩小相位误差，再决定连续测光时段。其他源中，1583774486095457664 在 2028 年 4 月 7 日晚的完整覆盖概率约 3.8%，模型峰值约 509 ppm，可作备选。2444717551210583296 提示有发光伴星，不宜优先。</p>"""
    + caption(
        '数据与方法　<a href="https://arxiv.org/abs/2612.15890">Shahaf 等 · GAMS</a>　<a href="https://arxiv.org/abs/2612.30798">El-Badry 等 · OpenOrbit</a>　<a href="https://doi.org/10.1086/376833">Agol · 大光源近似</a>　<a href="https://doi.org/10.5281/zenodo.25403884">已有候选星历</a>。<br>感谢 ESA / Gaia / DPAC、Gaia@AIP、NASA TESS / MAST、MIT QLP、ASAS-SN Sky Patrol V3 和 ZTF / IRSA。完整清单、星历与代码见页脚链接。'
    ),
)
style = """
@page{size:A4;margin:0}*{box-sizing:border-box}body{margin:0;color:#163047;font:15.3px/1.72 Arial,"Noto Sans CJK SC",sans-serif;font-variant-numeric:tabular-nums;-webkit-print-color-adjust:exact}
section{width:210mm;height:297mm;position:relative;break-after:page;padding:13mm 16mm 14mm}section:last-child{break-after:auto}
header,footer{display:flex;justify-content:space-between;align-items:center;font-size:12px;letter-spacing:.8px;color:#486577}
header{border-top:4px solid #00786f;padding:10px 0 0}header strong{color:#00786f;font-size:13px;letter-spacing:1.6px}
footer{border-top:1px solid #acc6cf;padding-top:9px;position:absolute;bottom:10mm;left:16mm;right:16mm}
h1{font-size:30.5px;letter-spacing:-.6px;line-height:1.32;margin:24px 0 12px;color:#102c42}
h2{font-size:18.5px;color:#005e5c;margin:19px 0 6px;line-height:1.48}
p{margin:10px 0;text-align:justify}.lead{font-size:17px;color:#304f62;line-height:1.68;margin:0 0 17px}
table{font-size:13.6px;width:100%;border-spacing:0;border-collapse:collapse;line-height:1.5;margin:10px 0}
td,th{text-align:left;padding:7px 9px;border-bottom:1px solid #dce6e9}
th{font-weight:600;color:#fff;background:#163d52}tr:nth-child(odd) td{background:#f1f6f6}
a{color:#006b6c;text-decoration:none}section:nth-child(6) svg{width:94%}svg{width:100%;height:auto;display:block;margin:10px auto 7px;overflow:visible}
.caption{font-size:12.8px;line-height:1.64;color:#536c7d;margin:8px 0 10px}.note{border-left:3px solid #00816f;background:#e9f5f2;padding:12px 15px;margin:15px 0 11px;font-size:14.5px;line-height:1.66}
.kpi{display:grid;grid-template-columns:repeat(3,1fr);gap:18px;margin:22px 0}
.kpi div{border-top:1px solid #9bb7bd;padding-top:9px;font-size:13px;color:#536c7d}
.kpi strong{display:block;font-size:29px;line-height:1.25;color:#00786f}
"""
html = (
    '<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>Gaia DR4 中子星候选双星的自透镜检验</title><style>'
    + style
    + "</style>"
    + "".join(pages)
    + "</html>"
)
HTML(string=html).write_pdf(str(P / "Gaia_DR4_NS_Self_Lensing_CN.pdf"))
