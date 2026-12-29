from pathlib import Path
from weasyprint import HTML
import pandas as pd, numpy as np


def read(f):
    return pd.read_csv(f + ".csv", dtype={"id": str})


x = read("results")
s = read("sensitivity")
v = read("stress")
z = read("empirical")
a = read("roche")


def table(head, rows):
    return (
        "<table><thead><tr>"
        + "".join("<th>" + str(i) + "</th>" for i in head)
        + "</tr></thead>"
        + "".join(
            "<tr>" + "".join("<td>" + str(j) + "</td>" for j in row) + "</tr>"
            for row in rows
        )
        + "</table>"
    )


body = ""


def page(topic, title, inner):
    global body
    body += f'<section><div class="tag">GAIA DR4　 /　 {topic}　　·　　2026.12.29</div><h1>{title}</h1>{inner}</section>'


page(
    "01　结果摘要",
    "黑洞候选系统中有第二条轨道吗？",
    f"""
<div class="call">本轮没有找到能通过噪声复核、多重检验和物理筛选的额外伴星。最值得继续做精密 RV 的目标是 BH1。现有数据已经能检验它的短周期木星，但不足以对整个黑洞样本给出统一的行星发生率。</div>
<h2>从 176 个唯一源到 106 个分析目标</h2>
{table(['样本层级','数量','处理方式'],[['官方高可信 / 待定','26 / 29','全部纳入，保留原分级'],['官方已反驳或不可靠','71','排除 70 个，保留 1 个争议源'],['官方表之外的文献源','43','按 source_id 合并重复发表记录'],['Hipparcos 加速度对照','7','单列，不计入文献黑洞数']])}
<p>公开目录与所列论文共 99 个分析目标。争议源 4254464831022874240 在官方表中标为 RV 不一致，在 OpenOrbit 中为 BH28。不同论文重复使用 BH27、BH32 等编号。全文用十进制源号确认身份，OO 代表 OpenOrbit，纯数字代表官方 BHOI 后缀。</p>
<h2>哪些数据真正进入了似然函数？</h2>
{table(['观测组合','系统数','实际数据量'],[['仅 Gaia 天测','54','全部样本共 9,733 次 Gaia 过境'],['Gaia 天测与 RV，无 Hip','42','全样本共 1,574 条 RV，其中地面 167 条'],['Gaia 与 Hip，无有效 RV','2','HIP 55207、62149'],['Gaia、Hip 与 RV','8','含 7 个对照源和 HIP 98778']])}
<p>10 颗星合计使用 1,264 条 Hipparcos 扫描。共 94 个系统可搜索可见星内侧伴星，37 个可测试环双星轨道，两者覆盖 103 个唯一源。BH16、OO36、OO40 在采用的周期边界内没有窗口。</p>
<div class="note">样本范围限于本次核对的官方表和所列论文。没有穷尽地面档案，未对无效 RVS 光谱重新提取速度。联合拟合的主轨道以已有周期为起点，第二周期在允许范围内盲搜。</div>""",
)
page(
    "02　信号复核",
    "哪些周期峰经得住复核？",
    """
<p>高斯阈值筛出 14 个内侧峰和 5 个外侧峰。把两类数据的误差分别放大至各自残差水平后，仅 HIP 79133 的单源概率仍低于 1%。对 131 个搜索窗口作 Bonferroni 校正，整体 5% 对应单窗口 0.0382%，没有峰达到这一标准。</p>
"""
    + table(
        ["系统", "周期 / 天", "分通道 p", "主要判断"],
        [
            ["HIP 79133", "27.2407", "0.0046", "几何不允许，见下文"],
            ["BHOI-123 外侧", "2801.91", "0.0144", "仅部分轨道，主模型失配"],
            ["BHOI-107", "2.7246", "0.0940", "巨星半径否决"],
            ["BHOI-108", "2.0150", "0.1142", "RV 噪声主导"],
            ["BH17", "2.1448", "0.2951", "对噪声模型敏感"],
            ["BH4 外侧", "12.4912", "0.3915", "无稳健证据"],
        ],
    )
    + """
<h2>HIP 79133　27 天轨道会进入恒星内部</h2>
<p>95 次 Gaia 过境、83 条 Hip 扫描和 58 条 RV 给出这一峰。局部圆轨道联合采样得到周期 27.223 天，条件质量中位数 19.0 M<sub>J</sub>，16–84 分位为 13.9–33.8 M<sub>J</sub>。改善主要来自 RV，天测只贡献约 1.1 的 χ² 降幅。BIC 相对单轨道反而升高 2.9。</p>
<div class="call">用主星质量 9.82 M☉ 和校准 log g = 0.54 推得半径约 280 R☉。27.22 天的轨道半长轴仅约 82 R☉。除非主星参数或光谱归属严重有误，这个峰无法解释为绕该巨星运行的褐矮星。</div>
<h2>BHOI-107 和 108　两类噪声不能共用一个比例</h2>
<p>这两颗星的 RV 残差分别需要约 2.10 和 2.15 倍误差尺度。逐点随机翻转残差符号给出极低的尾概率，但分通道高斯复核均超过 9%。BHOI-107 的 DR3 半径约 80 R☉，而 30 M<sub>J</sub> 情景下主星洛希瓣仅约 14 R☉。不建议依据这些峰申请行星确认观测。</p>
<div class="note">表中 p 是对该窗口最高峰的模拟尾概率。它不等于伴星不存在的后验概率。分通道放大可能同时吸收真实信号，因此这里采用保守判定。</div>""",
)
stats = []
for m, g in z.groupby("mass"):
    t = a[a.mass == m]
    p = g.recovered.sum() / g.n.sum() * 100
    stats.append(
        [
            m,
            g.n.sum(),
            f"{100*t.recovered.sum()/t.n.sum():.1f}%",
            f"{p:.1f}%",
            f'<div class="bar" style="width:{p*5:.1f}%"></div>',
        ]
    )
page(
    "03　注入恢复",
    "木星灵敏度集中在少数目标",
    """
<p>每源每质量 128 次。在内侧窗口分别进行 72,192 次高斯注入和 72,192 次残差符号重采样注入，外侧另有 28,416 次高斯注入。稳定性初筛后，94 颗内侧源中 66 颗有半径估计，56 颗有至少一次注入通过主星洛希瓣检验。下表只统计每组通过的 36,008 次试验。</p>
"""
    + table(["质量 / Mⱼ", "有效次数", "高斯恢复率", "残差恢复率", "刻度 0–20%"], stats)
    + """
<p>以注入次数加权。两个噪声模型分别定阈值。额外伴星取暗伴星近似，因此大质量端未扣除伴星光通量。半径来自同源号 DR3 GSP-Phot 或七颗对照星的光谱重力，具有模型依赖性。未测半径的系统保留在完整表中。</p>
<h2>BH1　短周期木星的关键检验</h2>
<div class="call">64 次 Gaia 过境、24 条有效 Gaia RV 和 115 条地面 RV 联合拟合得到主周期 185.387 天、偏心率 0.4323。内侧搜索范围 1–6.89 天。1 M<sub>J</sub> 的正确周期恢复为 126/128（高斯）和 127/128（残差）。</div>
<p>BH1 最强峰 1.9903 天，高斯全频段 p = 0.629，局部二轨道模型的 BIC 增加 24.1。115 条地面 RV 包括 40 条 ESPRESSO、53 条 FEROS、13 条 TRES 和 9 条 HIRES。上述恢复率以星为单位，只适用于给定周期分布、圆轨道和随机倾角。</p>
<h2>标称 1% 阈值在真实残差下偏乐观</h2>
"""
    + table(
        ["内侧空试验", "越阈次数 / 48,128", "假阳性率"],
        [
            ["高斯定阈、高斯验证", "453", "0.94%"],
            ["高斯定阈、残差翻转验证", "3,085", "6.41%"],
            ["残差定阈、独立残差翻转验证", "429", "0.89%"],
        ],
    )
    + """<p>外侧高斯验证为 202/18,944（1.07%），换成残差翻转为 843/18,944（4.45%）。残差翻转不保留跨历元时间相关，实际天体物理误报率仍可能更高。</p>""",
)
page(
    "04　方法与限制",
    "从联合似然到第二轨道检验",
    """
<h2>主轨道后验</h2>
<p>按过境合并 AGIS 采用的沿扫描方向 CCD 测量。常规样本加 0.04 mas 误差底，Gaia 有效 RV 加 0.3 km/s，BH1 地面数据加 5 m/s。七颗对照沿用 HipDR4 的权重与参考架修正。另三颗由 Hip2 Java IAD 重建，位置与自行偏差先验为 1 mas、0.22 mas/yr。地面 HJD 近似置于共同时间轴。</p>
<p>联合拟合位置、视差、自行、各仪器零点和共同轨道。线性项采用平坦先验并解析消去，天测光心振幅与 RV 半振幅自由，二者共享相位和轨道几何。局部 ln P 半宽为 0.045，短于 10 天取 0.0003，长于 1900 天取 0.35。e 在 0–0.98，倾角各向同性。约化 χ² 大于 1 时按其平方根放大误差。</p>
<p>主模型每源 24 个 walker、450 步，丢弃前 150 步，每 3 步保留一次。选中 16 个内侧窗口（含 BH1 对照），在峰附近同时重拟合主轨道和圆形内轨道，固定距离与主星质量，质量对数均匀 0.05–310 M<sub>J</sub>，32 个 walker、600 步，丢弃前 300 步。结果为局部后验，未证明跨峰收敛。23 个主模型约化 χ² 大于 2。</p>
<h2>稳定范围与搜索统计量</h2>
<p>内侧半长轴小于近心点 Hill 半径的 0.3 倍，并满足顺行 Mardling–Aarseth 层级判据，取较严者。以 0.3 M☉ 伴星计算统一周期上界，最长 500 天，下限 2 天（BH1 为 1 天）。后验检查主星小于 Eggleton 洛希瓣。环双星下限取 3.5³ᐟ² 倍主周期，上限为 10 年与 1.5 倍数据跨度的较小值。这些是解析筛选，未做长期 N 体积分。</p>
<p>把圆轨道正余弦基投影到主模型局部切空间之外，天测和 RV 系数在盲搜时独立。每窗口 1,024 次空试验定阈，512 次独立验证。注入周期对数均匀、轨道面各向同性，要求全局最高峰过阈且周期误差低于 5%。20 个窗口追加 16,384 次残差翻转、4,096 次分通道噪声复核。未逐次进行全非线性重拟合。</p>
<div class="note">数据与文献　ESA Gaia DR4 bh_two_body_orbit、DataLink、Hipparcos-2。arXiv:2612.04279 表 D.1、2312.05313 表 3、2612.30798、2612.33435、2612.29369、2612.41239、2612.05617、2612.13669。样本表及脚本见配套复现包。</div>""",
)
for j in range(0, len(x), 27):
    rows = []
    for r in x.iloc[j : j + 27].itertuples():
        rows.append(
            [
                r.id,
                r.name.split("+")[0],
                f"{r.ng}/{r.nh}/{r.nr}",
                f"{r.P50:.2f}",
                f"{r.chi:.2f}",
                f"{r.peak:.3f}" if np.isfinite(r.peak) else "—",
                f"{r.pgauss:.4f}" if np.isfinite(r.peak) else "—",
            ]
        )
    page(
        "附表　/　逐源结果",
        f"主轨道与内侧搜索　{j+1}–{j+len(rows)}",
        '<p>历元依次为 Gaia 过境、Hip 扫描、RV。P₁ 为局部后验中位数，P₂ 为最高峰，单位为天。p 为高斯空试验尾概率，不能直接认定为检出。横线表示无内侧窗口。</p><div class="small">'
        + table(["Gaia source_id", "来源", "历元", "P₁", "χ²ν", "P₂", "p"], rows)
        + "</div><p>来源仅显示首项。完整交叉标识、约束及复核结果见 input.csv、results.csv 和 stress.csv。</p>",
    )
css = """@page{size:A4;margin:17mm 16mm 18mm;@bottom-left{content:'GAIA  /  BLACK HOLE BINARIES        •        轨道分析工作稿';font-size:8pt;color:#47677b}@bottom-right{content:counter(page) '   /   ' counter(pages);font-size:9pt}}body{font:10.2pt/1.6 'Noto Sans CJK SC';color:#19364b;margin:0}section{break-before:page}section:first-child{break-before:auto}.tag{font-size:9pt;color:#097a76;letter-spacing:1px;border-top:3px solid #117e7a;padding-top:9px}h1{font-size:21pt;margin:11px 0 17px;line-height:1.32}h2{font-size:13pt;margin:16px 0 6px;color:#126960}p{margin:8px 0}table{width:100%;border-collapse:collapse;font-size:9.3pt;line-height:1.35}td,th{text-align:left;padding:6px;border-bottom:1px solid #d4e0e4}th{color:white;background:#20465d}tr:nth-child(even){background:#eff5f6}.small table{font-size:8.3pt}.small td{padding:5px 3px}.call{background:#e7f4f1;padding:12px 15px;border-left:4px solid #158079;margin:12px 0}.note{font-size:9pt;color:#40576c;border-top:1px solid #8aa5b1;padding-top:8px;margin-top:13px}.bar{height:8px;background:#13847d}"""
HTML(string='<meta charset="utf-8"><style>' + css + "</style>" + body).write_pdf(
    "Gaia_BH_Orbit2_CN.pdf"
)
