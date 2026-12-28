"""Typeset the public Chinese research note. Paths point to macOS system fonts."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
import csv, re, math, json

base = Path(__file__).resolve().parents[1]
out = base / "Snowline_review_CN.pdf"
out.parent.mkdir(parents=True, exist_ok=True)


def read(t):
    with open(base / "results" / (t + ".csv")) as f:
        return list(csv.DictReader(f))


for name, weight in [("SC", "Light"), ("SB", "Medium")]:
    fm.registerFont(
        TTFont(name, "/System/Library/Fonts/STHeiti " + weight + ".ttc", subfontIndex=1)
    )
for name, f in [("AT", "Arial"), ("AB", "Arial Bold")]:
    fm.registerFont(TTFont(name, "/System/Library/Fonts/Supplemental/" + f + ".ttf"))
W, H = A4
L = 44
R = W - L
A = R - L
c = canvas.Canvas(str(out), pagesize=A4, pageCompression=1, invariant=1)
c.setTitle("水雪线附近的巨行星分布 | 样本、灵敏度与后续检验")
c.setAuthor("Gaia-DR4 / Snowline")
c.setSubject("CLS、Gaia 与 Zhang 样本的比较和统计检验")
ink = "#122F43"
muted = "#4B6270"
teal = "#006965"
sea = "#10827C"
pale = "#E9F5F2"
warm = "#9A481C"
sand = "#FFF2E6"
rule = "#D0DEDF"
light = "#F2F6F7"
white = "#FFFFFF"
gray = "#758A99"


def color(s):
    return HexColor(s)


def box(x, y, w, h, co):
    c.setFillColor(color(co))
    c.rect(x, H - y - h, w, h, stroke=0, fill=1)


def line(x, y, X, Y, co=rule, w=0.6, dash=None):
    c.setStrokeColor(color(co))
    c.setLineWidth(w)
    c.setDash(dash or [])
    c.line(x, H - y, X, H - Y)
    c.setDash([])


def circ(x, y, rad, co, fill=True):
    c.setStrokeColor(color(co))
    c.setFillColor(color(co) if fill else color(white))
    c.setLineWidth(1.4)
    c.circle(x, H - y, rad, fill=1, stroke=1)


def sw(s, f, z):
    return fm.stringWidth(s, f, z)


used = {}


def txt(x, y, s, z=10.5, f="SC", co=ink, align="l", limit=None):
    s = str(s)
    if not s:
        return
    used.setdefault(f, set()).update(s)
    if limit and sw(s, f, z) > limit:
        z = z * limit / sw(s, f, z)
    c.setFillColor(color(co))
    c.setFont(f, z)
    if align == "r":
        x -= sw(s, f, z)
    if align == "c":
        x -= sw(s, f, z) / 2
    if x + sw(s, f, z) > R + 0.5 or x < L - 0.5:
        print("Margin", page, x, x + sw(s, f, z), s[:25])
    c.drawString(x, H - y, s)


def wrap(s, f, z, w):
    tokens = re.findall(
        r"(?:HD |TOI-)?[+−]?[A-Za-z0-9]+(?:[.,/_+−–-][A-Za-z0-9]+)*(?:%| MJ| au)?[，。；、）%]*|.", s
    )
    rows = []
    r = ""
    for t in tokens:
        r2 = r + t
        if sw(r2, f, z) <= w or not r:
            r = r2
            continue
        if t[0] in "，。！、？）】”％%》：" and r:
            rows.append(r[:-1].rstrip())
            r = r[-1] + t
            continue
        if r[-1] in "（“【《":
            rows.append(r[:-1].rstrip())
            r = r[-1] + t
            continue
        rows.append(r.rstrip())
        r = t.lstrip()
    if r:
        rows.append(r.rstrip())
    return rows


def para(y, s, x=L, w=A, z=10.8, dy=17.7, co=ink, f="SC"):
    for ss in s.split("\n"):
        for t in wrap(ss, f, z, w):
            txt(x, y, t, z, f, co)
            y += dy
    return y


def sub(y, s):
    box(L, y - 11, 3, 13, teal)
    txt(L + 10, y, s, 13.1, "SB")


def note(y, s, co=muted):
    return para(y, s, z=9.35, dy=14.9, co=co)


def band(y, title, s, ht=65, style="t"):
    u = (pale, teal) if style == "t" else (sand, warm)
    box(L, y, A, ht, u[0])
    txt(L + 13, y + 19, title, 11.4, "SB", u[1])
    end = para(y + 37, s, L + 13, A - 26, z=10.25, dy=16)
    if end - 12 > y + ht:
        print("band overflow", page, end - 12 - y - ht, s[:20])
    return y + ht


def table(y, headers, rows, ws, align=None, rh=24, hl=None, z=10.0):
    n = len(headers)
    ws = [A * x / sum(ws) for x in ws]
    if not align:
        align = "l" + "c" * (n - 1)
    for j, row in enumerate([headers] + rows):
        header = j == 0
        if header:
            box(L, y, A, rh, ink)
        elif hl is not None and j - 1 in hl:
            box(L, y, A, rh, pale)
        elif j % 2:
            box(L, y, A, rh, light)
        xx = L
        for i, v in enumerate(row):
            fg = white if header else (teal if hl is not None and j - 1 in hl else ink)
            b = align[i]
            f = "SB" if header or (hl is not None and j - 1 in hl) else "SC"
            x = xx + (ws[i] / 2 if b == "c" else ws[i] - 7 if b == "r" else 7)
            txt(x, y + rh * 0.5 + z * 0.34, v, z - 0.3 if header else z, f, fg, b, ws[i] - 11)
            xx += ws[i]
        y += rh
    line(L, y, R, y)
    return y


def ref(x, y, text, url):
    w = sw(text, "SC", 9.3)
    txt(x, y, text, 9.3, "SC", teal)
    line(x, y + 2, x + w, y + 2, sea, 0.4)
    c.linkURL(url, (x, H - y - 4, x + w, H - y + 10), relative=0, thickness=0)
    return x + w + 15


def refs(y, items):
    x = L
    for t, u in items:
        x = ref(x, y, t, u)


def start(i, label, title, kicker):
    global page
    page = i
    c.bookmarkPage("s" + str(i))
    c.addOutlineEntry(title, "s" + str(i), 0, False)
    box(L, 30, 15, 3, teal)
    txt(L + 21, 35, "SNOWLINE     /     REVIEW    2026.12.28", 8.7, "AB", teal)
    txt(R, 35, label, 9.5, "SB", muted, "r")
    line(L, 47, R, 47)
    txt(L, 83, title, 22.6, "SB", ink, limit=A)
    txt(L, 107, kicker, 10.3, "SC", muted, limit=A)


def end(tag):
    line(L, 791, R, 791)
    txt(L, 809, tag, 8.5, "SC", muted, limit=440)
    txt(R, 810, "%02d   /   07" % page, 9.2, "AB", teal, "r")
    c.showPage()


ucls = "https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953"
ubon = "https://zenodo.org/records/15855983"
uz = "https://arxiv.org/html/2612.36627v1#A1"
uo = "https://arxiv.org/abs/2612.30798"
uc = "https://arxiv.org/abs/2612.33023"
ur = "https://arxiv.org/abs/1501.00980"
un = "https://arxiv.org/abs/2612.39610"
ul = "https://arxiv.org/abs/2612.27485"


# 1. Research overview
start(
    1, "研究摘要  /  2026 年 12 月", "水雪线附近还能保留多强的共同窄峰？", "近邻巨行星的轨道分布   ·   California Legacy Survey、Gaia DR4 与 Zhang 等的多行星样本"
)
box(L, 130, A, 99, ink)
txt(L + 15, 154, "目前还不能确认堆积峰随恒星质量移动", 14.1, "SB", white)
para(
    177,
    "不同窗宽给出的中心超额可以变号。已有样本还能检验哪些假设，取决于恒星质量范围、同一系统中保留几条轨道，以及检出后能否准确确定轨道。",
    L + 15,
    A - 30,
    11,
    18.1,
    white,
)
sub(258, "如何阅读这组检验")
para(
    281,
    "本次按公开巡天表复算窗口计数，逐个宿主检查模型差异，并用合成样本检验区分峰位标度的能力。所有计数均标明母样本。不同清单之间共享恒星和观测，不能直接相加。",
)
sub(352, "四个影响结论的环节")


def todo(top, no, title, s):
    txt(L, top + 1, no, 14.3, "AB", teal)
    txt(L + 33, top, title, 11.9, "SB", ink)
    return para(top + 20, s, L + 33, A - 33, 10.45, 16.3, muted)


todo(
    381,
    "01",
    "区分窗内轨道数和命中宿主数",
    "三巡天汇总中，113 条轨道有 15 条落入中心窗。计算份额上限需要至少命中一次的宿主数，以及每条轨道所属的质量层、所用探测响应和多行星处理方法。",
)
todo(
    456,
    "02",
    "检验中心超额对窗宽、质量门槛的敏感性",
    "在 505 星样本中，半宽由 0.100 收至 0.075 dex，校正后的中心超额从 +1.44 变为 −0.36。两者的重抽区间都跨零。固定外围边界后结论相同。",
)
todo(
    531,
    "03",
    "检验峰位标度对少数宿主的依赖",
    "342 颗搜索星中，低质量端仅有 HD 219134 h 入选。HD 128311 对简化模型的斜率比较影响最大。须用完整的真质量模型重检。",
)
todo(
    606,
    "04",
    "先核对联合选样，再扩大 RV 与天测搜索",
    "保留 Zhang 全部 70 个系统做交叉核对，单列用于动力学的 15 对。追踪 Gaia 视差缺失、目录未收录、信号未检出和轨道未定准四种情况。",
)
band(
    677,
    "本次复核的范围",
    "本版可复算 26 张统计表及 Zhang 交叉表。标为“前期汇总”的数字仅供比较，未重建 113 条轨道的联合选样、44.8% 上限、天测联合后验或 N 体积分。",
    76,
    "w",
)
refs(775, [("CLS I 公开数据", ucls), ("Bonomo 等补表", ubon), ("Naponiello 等", un), ("Zhang 等附录", uz)])
end("阅读顺序   02 窗宽   /   03 样本   /   04 峰位   /   05 上限   /   06 联合搜索   /   07 动力学")
# 2. Width audit
start(2, "观测与回收  /  CLS 505 星", "三颗行星改变了中心窗的计数", "保持同一批 505 颗恒星和同一批 16 条轨道，改变计数半宽 h。另列放低投影质量下限的结果。")
para(
    138,
    "用太阳质量表示恒星质量 m，R = 2.7 m au，x = a/R，y = log10(x)。三格边界依次为 −3h、−h、h、3h。每格按逐星平均回收率校正，差值 D 为中心减左右两格的均值。",
    z=10.45,
    dy=16.9,
)
txt(L, 192, "中心超额 D    /    每百颗搜索星、每单位 ln x 的行星数", 11.4, "SB")
txt(R, 192, "线段为整星重抽的中间 95% 范围", 9.1, "SC", muted, "r")
data = read("widths")
fig = [data[k] for k in (2, 1, 0, 5, 3)]
y0 = 220
box(L, y0 - 13, A, 24, light)
for xj, text0 in [
    (L + 6, "质量下限"),
    (L + 63, "半宽"),
    (L + 105, "左 / 中 / 右"),
    (L + 178, "D"),
    (L + 225, "95% 区间"),
]:
    txt(xj, y0 + 2, text0, 9, "SB", muted)


def toX(v):
    return L + 310 + (v + 5.8) / 10.75 * (A - 318)


for j in [-4, -2, 0, 2, 4]:
    X = toX(j)
    line(X, y0 + 14, X, 382, teal if not j else rule, 0.9 if j == 0 else 0.45)
    txt(X, 396, ("%+d" % j if j else "0"), 8.6, "AT", muted, "c")
for i, d in enumerate(fig):
    yy = 249 + i * 29.5
    f = teal if i < 3 else warm
    if i == 3:
        line(L, yy - 17, R, yy - 17)
    txt(L + 7, yy, d["mass_min"] + " MJ", 10, "SB", f)
    txt(L + 64, yy, "%.3f" % float(d["w"]), 9.6, "AT")
    txt(L + 127, yy, d["counts"].replace("/", " / "), 9.8, "AT", ink, "c")
    v, lo, hi = [float(d[k]) for k in ("gap", "lo", "hi")]
    txt(L + 183, yy, "%+.2f" % v, 10, "AB", f, "c")
    txt(L + 251, yy, "[%+.2f, %+.2f]" % (lo, hi), 9.35, "AT", ink, "c")
    line(toX(lo), yy - 3, toX(hi), yy - 3, f, 1.65)
    for v0 in (lo, hi):
        line(toX(v0), yy - 6, toX(v0), yy, f, 0.85)
    circ(toX(v), yy - 3, 2.9, f)
note(
    416, "用 10,000 次配对整星重抽，每次重算格内回收率并保留未检出星。所有行共享观测，不能作为独立重复实验。MJ 表示木星质量，半宽单位为 dex。"
)
sub(468, "哪些轨道跨过了边界？")
table(
    482,
    ["宿主和相关轨道", "y", "h = 0.100", "h = 0.075", "估算的 σ(y)"],
    [
        ["HD 50554   2.27 au", "−0.0920", "中心", "内侧", "0.0137"],
        ["HD 74156   3.73 au", "+0.0787", "中心", "外侧", "0.0149"],
        ["HD 66428   3.45 au", "+0.0856", "中心", "外侧", "0.0123"],
    ],
    [33, 14, 18, 18, 17],
    rh=22.5,
)
note(
    592,
    "另有 HD 222582 与 HD 183263 的外轨道离开三格范围。固定最外边界为 ±0.30 dex，仅缩小中心窗并按实际格宽估计密度，D 仍为 −0.25，区间为 [−2.21, +2.13]。",
)
note(
    634,
    "只传播恒星质量误差、固定周期和入选名单时，a 随 m 的 1/3 次方变化。估算 σ(y) = 2σ(m) / [3m ln 10]，半宽 0.100 和 0.075 dex 的期望计数分别为 4.58 和 2.30。此检查没有包含完整轨道协方差。",
)
band(
    678,
    "下一步用后验抽样估计累积计数",
    "横轴画 h，纵轴画各条轨道进入中心窗的累计概率。叠加经选择函数处理的平滑模拟带，并标明哪个 h 事先指定。把计数半宽 h 与窄峰自身标准差 w 分开。",
    75,
)
note(774, "本页相邻窗口与第 3 页固定在 x = 2/2.7 的内侧窗定义不同。")
end("可核对附表   widths.csv   /   fixed_span.csv   /   supp16.csv   /   mass_perturbation.csv")


# 3. Sample crosswalk
start(3, "样本定义  /  CLS、HARPS、AAT", "先还原分母，再解释两个窗口", "对每个样本分别记录搜索星、至少有一条入选轨道的宿主及轨道数。")
sub(139, "CLS 的两个分母都能复现")
table(
    154,
    ["分析", "搜索星", "宿主 / 轨道", "投影质量 MJ", "a 范围 au", "注入 / 回收"],
    [
        ["CLS 矮星", "505", "14 / 16", "3–13", "0.5–10", "27,245 / 23,215"],
        ["CLS 巡天归属", "342", "44 / 52", "0.3–13", "1–10", "36,710 / 27,058"],
    ],
    [24, 11, 16, 16, 13, 20],
    rh=25,
    hl=[1],
)
para(
    250,
    "第一行按 CLS 恒星质量 0.6–1.2 和 log g > 4 重建。重力门槛为本次重建所用的选择。第二行据 Bonomo 表 3 首选巡天及表列恒星质量 0.6–1.2，使用 CLS 的 K、C 类信号中位数。两份恒星名单交集为 324 颗。",
    z=10.3,
    dy=16.3,
)
para(
    315,
    "加入 HD 168443 的高质量对照后，可对应 45 颗宿主、53 条轨道及其余 297 颗星。下文 52 条轨道的比较排除了该对照。",
    z=10.3,
    dy=16.3,
)
sub(372, "同一组窗口计数可以来自不同的轨道名单")
table(
    387,
    ["口径", "宿主", "轨道", "内侧", "雪线", "两窗均有", "雪线宽窗"],
    [
        ["前期汇总", "100", "113", "31", "15", "3", "24"],
        ["替代 A   首选巡天", "112", "125", "35", "19", "5", "29"],
        ["替代 B   外部仅单巡天", "98", "111", "31", "15", "3", "24"],
    ],
    [31, 10, 10, 10, 10, 14, 15],
    rh=24,
    hl=[0],
)
note(
    503,
    "内侧窗中心为 x = 2/2.7，雪线窗中心为 1，半宽均为 0.075 dex。最后一列把雪线窗半宽放到 0.095 dex。计数均按轨道。两窗均有指同一轨道同时进入两个窗口。",
)
para(
    550,
    "两套替代规则固定同一批 CLS 轨道。A 按 Bonomo 表 3 指定的巡天去重，外部样本同样限于 0.6–1.2 倍太阳质量。表 6 给出轨道和雪线换算用的质量。B 再剔除外部跨巡天宿主。两者均不能确定前期汇总的逐轨道名单。",
    z=10.3,
    dy=16.6,
)
para(
    616,
    "A 比 B 多出的雪线窗轨道有 HD 196050 b、HD 216435 b、HD 216437 b 和 π Men b。两窗之差恰好都为 16，但总数、宿主和探测响应不同，显著性与份额上限都需重算。",
    z=10.3,
    dy=16.6,
)
band(
    675,
    "复算三巡天份额上限还需要的资料",
    "逐条列出恒星别名与巡天归属、恒星质量来源、质量类型和剔除理由。对 88 条最小质量与 25 条其他质量记录，分别做统一观测量和真质量前向模型检验。",
    74,
    "w",
)
refs(773, [("Bonomo 等表 3、6（Zenodo）", ubon), ("CLS I 原始表和注入", ucls)])
end(
    "可核对附表   membership_719.csv   /   main_CLS52.csv   /   alternative_rv.csv   /   survey_rules.csv"
)
# 4. Gamma
start(
    4,
    "标度比较  /  条件拟合与模拟",
    "峰位随恒星质量移动的证据有多强？",
    "宽峰满足 log a = log A + γ log m。固定半长轴、固定周期、线性雪线分别对应 γ = 0、1/3、1。",
)
para(
    140,
    "固定半长轴、固定周期和线性雪线对应三条指定的斜率。比较时给两个投影质量档各自的自由截距。以下结果只量化已检出轨道对斜率比较的影响。",
    z=10.4,
    dy=17,
)
band(
    194,
    "低质量端的一条轨道就在质量门槛边上",
    "92 颗 m ≤ 0.8 的恒星中，只有 HD 219134 h 进入 52 条轨道。其 m = 0.79，投影质量 0.308 MJ，CLS 给出的上下分位点为 0.294 和 0.322。门槛改至 0.31 MJ 后这组为零。",
    77,
    "w",
)
sub(298, "独立核对   逐颗删除宿主，检查 52 条轨道的拟合")
table(
    313,
    ["保留方式", "宿主 / 轨道", "Δ ln L", "含义"],
    [
        ["全部保留", "44 / 52", "+0.412", "轻微偏向线性标度"],
        ["去掉 HD 219134", "43 / 51", "+0.492", "低质量端没有入选轨道"],
        ["去掉 HD 128311", "43 / 50", "−0.041", "两条近 2∶1 轨道一起去掉"],
        ["剔除与宽间距 15 对重叠者", "34 / 40", "+0.134", "删去 10 个重叠系统"],
        ["剔除与 Zhang 70 星重叠者", "26 / 26", "−0.478", "同时删去全部 8 个双轨道宿主"],
    ],
    [33, 17, 14, 36],
    align="lccl",
    rh=23.4,
    hl=[2],
)
note(
    473,
    "Δ ln L 为线性雪线减固定周期的最大对数似然差。固定已检出宿主和投影质量档，采用 0.25 dex 宽的对数正态分布，各档分别拟合截距，按 CLS 分格回收率在 1–10 au 内归一化。没有估计发生率。结果依赖简化的响应与宽度假设。",
)
para(
    538,
    "每星取一条的 256 种选法得到 −0.764 至 +0.954，中位数 +0.102。它们共享观测。HD 128311 两个周期约 453 和 918 天，宜检查动力学稳定解，并按整个系统评估预测。删除该星后的变号也随假定宽度而变。",
    z=10.35,
    dy=16.5,
)
sub(612, "如果线性雪线为真，当前样本能认出来吗？")
para(
    636,
    "以当前 52 个轨道位置对应的宿主和投影质量档为条件，模拟 5,000 份样本。假定两档截距 2.6、3.4 au，宽度均为 0.25 dex。线性标度优于固定周期的模拟占 64.4%，优于固定年龄盘标度的占 51.8%。这是两两比较胜率，不代表发现概率。",
    z=10.35,
    dy=16.5,
)
para(
    703,
    "下一步让完整模型从未检出星开始模拟。分别注入四种真斜率和无内部峰的分布，同步重拟合截距、宽度、质量函数与选择响应，再报告误选率和区间覆盖率。",
    z=10.35,
    dy=16.5,
    co=teal,
)
refs(772, [("HD 128311 的动力学拟合", ur), ("Zhang 等轨道表", uz), ("Chachan 等的标度检验", uc)])
end(
    "可核对附表   conditional_deletions.csv   /   zhang_sensitivity.csv   /   one_per_host_256.csv   /   slope_forecast.csv"
)


# 5. Upper limits
start(5, "条件上限  /  前期汇总与校准方案", "44.8% 需要附带哪些条件？", "F 是已检出宿主所代表分层的检出前窄峰份额。先在宿主内按轨道平均，再对宿主等权。")
para(
    139,
    "请将三个量分开报告。H 是归一化前的峰高倍数，F 是这里的条件份额，发生率则需要全部搜索星。今天的对齐程度也不直接给出行星出生在雪线附近的比例。",
    z=10.4,
    dy=17.1,
)
txt(L, 198, "前期汇总   八种设定中最宽松的上限", 11.9, "SB")
txt(R, 198, "按宿主等权的 F 单侧 95% 上限", 9.55, "SC", muted, "r")
x0 = L + 48
x1 = R - 25
yt = 226
yb = 358


def fx(u):
    return x0 + u / 0.18 * (x1 - x0)


def fy(p):
    return yb - (p - 0.3) / 0.7 * (yb - yt)


for v in [0.3, 0.5, 0.7, 0.9]:
    y = fy(v)
    line(x0, y, x1, y, warm if v == 0.5 else rule, 0.8, [3, 2] if v == 0.5 else None)
    txt(x0 - 9, y + 3, "%d%%" % round(v * 100), 9, "AT", warm if v == 0.5 else muted, "r")
svals = [0, 0.05, 0.10, 0.15, 0.18]
fractions = [0.448, 0.503, 0.638, 0.805, 0.9005]
for i, (u, v) in enumerate(zip(svals, fractions)):
    x, y = fx(u), fy(v)
    if i:
        line(fx(svals[i - 1]), fy(fractions[i - 1]), x, y, teal, 1.9)
    txt(x, yb + 17, "%.2f" % u, 9.3, "AT", muted, "c")
    txt(
        x,
        y + (16 if i == 0 else -10),
        ["44.8%", "50.3%", "63.8%", "80.5%", "90.05%"][i],
        10,
        "AB",
        teal,
        "c",
    )
for u, v in zip(svals, fractions):
    circ(fx(u), fy(v), 3.3, teal)
txt((L + R) / 2, 396, "额外峰位散布 s（dex）", 9.2, "SC", muted, "c")
note(
    419,
    "图中数字来自项目先前汇总，未用本版样本重拟。w = 0.075 dex。去掉 HARPS 时上限升至 51.0%，窄峰检出效率乘 0.75 时约为 50.9%。能否排除过半取决于这些假设。",
)
sub(474, "如何独立验证这个上限")
todo(
    502,
    "1",
    "把统计量写到可以逐步复算",
    "列出两个半宽的宿主命中数 K、同宿主重复命中数、各分层峰内检出积分和尾概率反演。说明共同峰位偏移如何在同一宿主内共享，并给出最大化 F 的约束与数值精度。",
)
todo(
    578,
    "2",
    "用已知真值校验 95% 覆盖率",
    "在 F = 0、0.3、0.45、0.5、0.7 和 s = 0、0.05、0.10 下，各生成一批完整模拟。加入多行星、响应误差及同星质量误差。每格 10,000 次时，覆盖率 95% 附近的蒙特卡洛标准误约 0.22 个百分点。",
)
todo(
    657,
    "3",
    "把 0.74 处的探索性检验另列",
    "前期汇总中，固定 2.000 m au 的局部 p = 0.0054。搜索最强对比位于 2.048 m au，对应校正后 p = 0.139。再允许四种子样本时为 0.277。每次零假设模拟都应重拟平滑背景并重复同一套搜索。",
)
note(753, "附带的理想单轨道算例用于测试程序。100 个独立宿主、15 个命中、完整检出、无截断时，F 的上限为 32.45%。该算例的假设不同，不能替代前期汇总的 44.8%。")
end("附表   toy_upper_tests.csv   /   解析校验只针对独立同分布的简化情形")
# 6. Selection and follow-up
start(6, "选择函数  /  天测与速度时序", "怎样把 RV 与天测真正联合起来？", "先从已定义的搜索星出发，按真实观测时刻模拟未检出、趋势信号和可定轨信号。")
sub(139, "相同的目标数可以来自不同的天测样本")
table(
    155,
    ["条件", "母样本", "候选", "能确认的内容"],
    [
        ["原项目近邻样本", "339,385", "448", "低、中、高质量组为 181、150、117"],
        ["前期汇总", "318,136", "403", "需给出额外筛选步骤与目标标识"],
        ["原样本只收紧 m ≤ 1.2", "318,764", "403", "比前期汇总多 628 颗母样本星"],
        ["原样本只收紧颜色残差", "298,337", "403", "把绝对残差上限从 0.15 改为 0.10"],
    ],
    [30, 15, 12, 43],
    align="lccl",
    rh=24,
    hl=[1],
)
note(
    295, "最后两行是两个示例，两份各含 403 个候选的名单仅重合 367 个。无法仅凭总数确定哪一份对应前期汇总。请导出星表及逐步筛选计数，注明无主表视差、亮度限制和备用天测解的处理。"
)
para(
    347,
    "两套噪声设定使用同一批 Gaia 目标。评估窄峰时要留出天空区域，对每个天区配对比较。伴星质量函数和偏心率分布也会影响选择，应与峰位标度同时变化，加入保留扫描时序的零信号对照。",
    z=10.3,
    dy=16.5,
)
sub(414, "用真实回收轨道校验窗口之间的转移")
table(
    428,
    ["CLS 输入位置", "注入", "回收标记", "留在分析域", "拟合落入中心", "且质量档正确"],
    [
        ["中心窗内", "5,527", "4,545", "4,516", "4,469", "4,435"],
        ["分析域内其余位置", "31,183", "22,513", "22,283", "38", "38"],
    ],
    [23, 13, 15, 16, 17, 16],
    rh=22.7,
)
note(
    517,
    "采用 342 星、投影质量 0.3–13 MJ、1–10 au、h = 0.075 dex，质量分界 3 MJ。上表按原始试验计数。38 次来自域内其他位置，尚未计入域外流入，也没有按真实行星分布重加权。",
)
sub(575, "可以立即启动的低质量端盲测")
para(
    600,
    "92 颗 m ≤ 0.8 的星中，87 颗有 RV 与 Gaia 配对时序，6 颗在原先 27 星先导表，其余 81 颗可做扩展试验。后者 78 颗的 RV 跨度达到三种参考周期各自的两倍。跨度只反映时间覆盖，81 颗都不应当作全新独立验证样本。",
    z=10.3,
    dy=16.5,
)
para(
    669,
    "随机分配空白对照、单行星、双行星和长周期趋势。隐藏真实周期和偏心率，分别用 RV、天测、两者联合盲搜。记录未检出、仅趋势、周期混叠、质量档误分和可靠定轨。把无配对时序的恒星保留在 RV 分支。",
    z=10.3,
    dy=16.5,
    co=teal,
)
refs(766, [("OpenOrbit 目录论文", uo), ("Chachan 等", uc), ("CLS I 原始回收记录", ucls)])
end(
    "可核对附表   gaia_rule_summary.csv   /   injection_migration.csv   /   design_342.csv   /   low_mass_81.csv"
)
# 7. Dynamics
start(
    7,
    "目录重叠  /  动力学约束",
    "Zhang 样本能检验哪些演化历史？",
    "70 个已知系统、46 对轨道方向受约束的巨行星与宽间距子样本的 15 对分属不同筛选层级。",
)
sub(139, "从 70 个已知系统到不同的比较样本")
para(
    164,
    "70 个宿主中 25 个进入近邻母样本。20 个在 Gaia 主表缺视差，其中 17 个换用备用视差后可过相同筛选。按 Zhang 表列恒星和伴星质量筛选，23 个系统的 31 条轨道进入比较，三格计数为 2、5、5。",
    z=10.5,
    dy=17,
)
para(
    233,
    "另取 15 对宽间距系统检查动力学。8 个宿主在近邻母样本中，只有 14 Her 也进入 448 个候选。70 星与 CLS 的 44 个宿主重合 18 个，含全部 8 个双轨道宿主。删除重叠者也会改变多行星系统比例。",
    z=10.5,
    dy=17,
)
sub(303, "HD 156279 的几何和能量是两项不同的约束")
table(
    317,
    ["问题", "前期汇总", "建议增加的检验"],
    [
        ["双近圆起点", "排除比例从 99.7% 降至 57.1%", "检查额外加速度和周期长尾"],
        ["一次逃逸的能量要求", "速度下限约 29.41–29.51 km/s", "独立历元预测与坐标核验"],
        ["有限次散射", "两档精度选出 48、56 个终态", "按原初态配对并追踪稀有尾部"],
    ],
    [26, 35, 39],
    align="lll",
    rh=24.5,
)
para(
    436,
    "用 Zhang 代表值做独立量级核对。取 m = 0.94，两颗质量 10.2 和 10.4 MJ，轨道 0.50 和 5.50 au。假定从 R 以外出发、相邻至少 3 个相互希尔半径、逃逸者 13 MJ、无其他耗散，遍历六种质量次序，开普勒能量近似给出约 29.9 km/s。",
    z=10.35,
    dy=16.7,
)
note(
    503,
    "上述能量量级忽略了行星间相互作用余项。速度指特定起点、质量与耗散预算下的理论要求。若取超过 29.5 km/s 为一次命中，两档各零次命中，在档内初态独立同分布时有 6.05% 和 5.21% 的单侧上限。两档复用初态。",
)
sub(579, "把可证伪的预测写在新数据之前")
para(
    604,
    "优先用现有 RV 与 Gaia 模型预测未参与拟合的 Hipparcos 历元，核对协方差和参考架。若再联合拟合，避免重复计入同源的 HGCA 信息。并列给出不同模式的权重、有效样本量和独立运行间差异。",
    z=10.35,
    dy=16.3,
)
para(
    667,
    "比较散射实验和观测时，应统一半长轴与初始半径的定义，分别报告所有幸存系统和符合观测选择的子样本。把新增数据的观测时段、预测区间和判别规则预先固定。",
    z=10.35,
    dy=16.3,
)
note(730, "天测目录采用 El-Badry 等的 OpenOrbit。Chachan 等讨论的伴星质量分布随恒星质量变化，与轨道峰位的标度是两个不同问题。")
refs(
    773, [("Zhang 等", uz), ("Lu 等", ul), ("OpenOrbit", uo), ("Chachan 等", uc), ("HD 128311", ur)]
)
end("可核对附表   zhang15.csv   /   cls_zhang.csv   /   energy_sanity.csv   /   zero_hits.csv")
for f, t in used.items():
    missing = [s for s in sorted(t) if ord(s) not in fm.getFont(f).face.charToGlyph]
    if missing:
        print("Missing glyphs:", f, missing)
c.save()
print(out)
