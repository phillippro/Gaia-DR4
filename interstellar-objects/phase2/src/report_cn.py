"""Chinese research update for the archived 2026-12-23 experiment.
The interpretation and narrative belong to this snapshot. Rerun tests before use.
"""

from common import *
from weasyprint import HTML
import fitz
from html import escape

url = "https://github.com/phillippro/Gaia-DR4/tree/main/interstellar-objects/phase2"
css = """
@page{size:A4;margin:18mm 16mm 17mm;
@top-left{content:"GAIA DR4     /     SOLAR SYSTEM      +      02";font: bold 8pt "DejaVu Sans";letter-spacing:1pt;color:#087e79}
@top-right{content:"未识别移动源复核     ·     2026.12.23";font:8.4pt "Noto Sans CJK SC";color:#486379}
@bottom-left{content:"星际天体搜寻    /    第二阶段     •     原报告附后";font:8pt "Noto Sans CJK SC";color:#5a7081}
@bottom-right{content:counter(page) "   /   6";font:bold 8.5pt "DejaVu Sans";color:#24536d}}
body{font:10.3pt/1.62 "DejaVu Sans","Noto Sans CJK SC";color:#142f43;margin:0}
section{break-before:page;border-top:2px solid #0b847d;padding-top:3.5mm}
section:first-child{break-before:auto}
.eyebrow{color:#00766f;font:bold 9pt "Noto Sans CJK SC";letter-spacing:1.4pt}
h1,h2,h3,p{margin:0} h1{font:700 21pt/1.37 "Noto Sans CJK SC";margin:2.2mm 0 3.5mm;letter-spacing:-.3pt}
h2{font:700 12.5pt/1.4 "Noto Sans CJK SC";margin:4.6mm 0 1.8mm;color:#0f425e}
p{margin:1.5mm 0 2.3mm}
.lead{font-size:11.1pt;line-height:1.62;color:#24485e;margin-bottom:3.8mm}
.strip{display:flex;margin:4mm 0;justify-content:space-between;gap:3mm}
.strip div{flex:1;background:#edf6f5;color:#15665f;padding:2.2mm 3.4mm;font-size:8.8pt}
.strip strong{display:block;font-size:20pt;line-height:1.3;color:#086961}
table{border-collapse:collapse;width:100%;font-size:9.15pt;line-height:1.5;font-variant-numeric:tabular-nums;margin:1.3mm 0 2.2mm}
th{background:#153e57;color:white;font-weight:600}
th,td{padding:1.75mm 1.65mm;text-align:right;vertical-align:middle}
td{border-bottom:.48pt solid #d2e1e7}
td:first-child,th:first-child{text-align:left;white-space:nowrap}
tr:nth-child(even) td{background:#f1f6f8}
.assess td:last-child,.assess th:last-child{text-align:left;width:49%}
.assess td{padding:2.12mm 1.6mm}
.dense td,.dense th{padding:1.04mm 1.16mm;white-space:nowrap;font-size:8.8pt}
.dense tr:nth-child(1) td,.dense tr:nth-child(3) td{background:#dbf1eb;color:#075f58;font-weight:bold}
.call{padding:2.8mm 3.4mm;background:#e8f5f2;border-left:2.8pt solid #00877d;margin:3.7mm 0 2mm;font-size:10pt}
.warn{background:#fff4e9;border-left-color:#d4682b}
.note{font-size:8.7pt;color:#486476;line-height:1.57;margin:1.6mm 0 2.1mm}
b{color:#124966}img{display:block;width:100%;margin:2mm auto 1mm}
a{color:#006d67;text-decoration:underline} .mono{font:8.6pt "DejaVu Sans Mono";color:#20465b}
"""


def table(head, rows, cls=""):
    return (
        f'<table class="{cls}"><thead><tr>'
        + "".join("<th>" + str(s) + "</th>" for s in head)
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join("<td>" + str(v) + "</td>" for v in r) + "</tr>"
            for r in rows
        )
        + "</tbody></table>"
    )


def number(x, n=2):
    return f"{x:.{n}f}".replace("-", "−") if pd.notna(x) else "—"


def sid(x):
    return str(x).replace("-", "−")


def new(k, name, title, lead):
    return f'<section><div class="eyebrow">{k:02d}　/　{name}</div><h1>{title}</h1><p class="lead">{lead}</p>'


def fig(name):
    return '<img src="' + (P / "figures" / name).as_uri() + '">'


def build():
    s = pd.read_csv(R / "sources.csv")
    m = pd.read_csv(R / "Gaia_ISO_8_sources.csv")
    assert (
        len(m) == 17
        and m.n.sum() == 71
        and len(s) == 8
        and (s.min_logBF > 3).sum() == 6
    )
    assert len(pd.read_csv(R / "loo.csv")) == 69
    h = new(
        1,
        "结论与逐源判断",
        "Gaia DR4 的八组优先短弧能否成立？",
        "六组在改变误差与先验后仍强烈支持拆开原关联。一组对轨迹弯曲先验敏感，另一组缺少第二次过境的逐 CCD 天测。八组中没有一组获得可信的地面轨迹支持。",
    )
    h += '<div class="strip"><div><strong>17</strong>过境位置，来自 8 组短弧</div><div><strong>71</strong>合格 CCD 点，完成 69 次删点</div><div><strong>0</strong>具备可信星际轨道的目标</div></div>'
    h += "<h2>优先保留一次观测，撤下原有配对</h2><p>−4165652495 的两处位置在两次扫描中都可见。第一次光心漂移显著，第二次与静止相容。更值得追查的是 <b>−4172920543 第一次过境</b>，其扫描方向斜率经逐点剔除仍显著，附近缺少清晰的固定源对应体。单次一维测量无法确定日心轨道。</p>"
    h += table(
        ["未识别源 ID", "合格点数", "基准 Δ", "最低 Δ", "判断与主要证据"],
        [
            (
                sid(r.source_id),
                " / ".join(map(str, m[m.source_id == r.source_id].n)),
                number(r.logBF_split_link),
                number(r.min_logBF),
                r.note_cn,
            )
            for r in s.itertuples()
        ],
        "assess",
    )
    h += """<p class="note">Δ 表示 log₁₀［拆分模型证据 / 原关联模型证据］。最低值取自 8 套设定，点数按时间顺序排列。正值支持拆分，第 4 页详述模型。横线表示只有一次可测斜率。负号属于原始 source_id。</p>
 <div class="call"><b>样本范围</b>　从 1,957 组未识别源中选出拟合差且至少一次过境内名义斜率超过 5σ 的 8 组。它们与原报告中的 8 组地面暂定关联分属两份名单。本轮不把筛选前的正能量概率用于判定星际起源。</div></section>"""
    h += new(
        2,
        "重点目标　/　−4165652495",
        "两处光源在两次扫描中都出现",
        "2017 年 5 月 9 日，Gaia 在相隔 6.005 小时的两次扫描中记录了这组短弧。若这两个位置属于近似匀速运动的同一天体，两次沿扫描速度都应接近 +6 mas/s。",
    )
    h += fig("ccd_-4165652495.png")
    h += """<p class="note">上图以首个合格点为时间和相对位移原点，虚线仅固定预测斜率，各自平移截距。斜率单位为 mas/s。下图为每次删点后的中位数与 95% 可信区间。绿色带为完整样本的 95% 区间。</p>"""
    h += table(
        ["UTC", "过境 ID", "原关联预测", "稳健斜率与 95% 区间", "删点中位数范围"],
        [
            [
                "12:48:14.981",
                "71259460735481359",
                "+5.988",
                "+4.367 [4.122, 4.616]",
                "4.312 至 4.508",
            ],
            [
                "18:48:31.491",
                "71273295303833442",
                "+5.979",
                "−0.005 [−0.759, 0.769]",
                "−0.108 至 0.585",
            ],
        ],
        "dense",
    )
    h += """<h2>错配证据来自独立的星载记录</h2>
 <p>在另一过境的扫描窗口内，距第一处和第二处原始坐标分别仅 0.097″ 和 0.148″ 各有一条记录。把其他日期也计入，两处分别在 7 个其他窗口的 6 个和 7 个窗口内复现。最近的 Gaia DR3 源分别相距 0.083″ 与 0.068″。基准混合模型权重为 95.1%，仅描述斜率组合。</p>
 <h2>第一处的光心为什么移动？</h2>
 <p>第一处旁有 G = 16.76 的亮星，距粗定位 0.825″，沿扫描投影为 +802 mas。相对 G = 20.51 的近邻暗源，CCD 光心从 +168 移至 +314 mas，方向朝向亮星。两次过境的 G 为 19.54 和 20.39，测光标志分别为 3 和 4。混光、窗口截断或移动源叠加均需检验，现有数据无法分清。</p>
 <p class="note">复核可从 DR3 源 6725581342844252416、亮邻星 6725581338550700416 和第二处源 6725580930527302144 入手。前两者的相对位置与各 CCD 端点投影保存在 neighbors.csv。</p></section>"""
    h += new(
        3,
        "逐 CCD 天测　/　17 次过境",
        "只有两次过境在每次删点后仍有强斜率证据",
        "以自由斜率与零斜率的 log₁₀ 贝叶斯因子大于 3 为诊断阈值。青色两行在任意一次删点后仍过阈值。这一比较尚未为固定星加入相关光心漂移。",
    )
    z = []
    for a in m.itertuples():
        z.append(
            [
                sid(a.source_id) + f" · {a.visit}",
                str(a.n),
                number(a.chain),
                number(a.slope),
                f"[{number(a.lo)}, {number(a.hi)}]" if a.n else "—",
                number(a.logBF),
                number(a.loo_min) + " 至 " + number(a.loo_max) if a.n >= 3 else "—",
                number(a.loo_min_logBF),
            ]
        )
    h += table(
        [
            "源 ID · 次序",
            "点数",
            "预测",
            "拟合",
            "95% 区间",
            "log₁₀ B",
            "删点斜率范围",
            "最低值",
        ],
        z,
        "dense",
    )
    h += """<p class="note">速度单位为 mas/s，拟合值取后验中位数，末列为删点后最低 log₁₀ B。预测值由首尾粗定位之差投影得到。沿扫描方向的正负号随扫描角定义。横线表示无法计算。</p>
 <h2>如何处理质量标志与稀疏过境</h2>
 <p>16 次有标准逐 CCD 记录的过境共 99 行，保留 71 行 astrometric_outcome_ccd = 1 的测量。15 次过境满足至少 3 点、跨度至少 9 秒且过境天测标志为 1，合计 69 次逐点删除。每次都重新积分所有剩余点的离群组合。</p>
 <p>−4159224401 的第二次过境仅有 2 点，相隔 4.86 秒，过境标志为 2。将它整次移除后，基准拆分证据由 5.03 降至 4.39，最宽弯曲先验下变为 −0.78。−4168496208 的第二次仅有星载位置，未填入零斜率。</p>
 <div class="call"><b>复现索引</b>　all_ccds.csv 保留全部原始标志，points.csv 记录投影和离群权重，loo.csv 给出每次被剔除的 observation_id、斜率、可信区间和证据。G、BP、RP 在同次过境内只计一次。</div></section>"""
    h += new(
        4,
        "贝叶斯模型　/　先验敏感性",
        "允许背景星光心漂移后，证据有多强？",
        "相邻 CCD 可共享位置误差，混光还可能产生连续的光心漂移。逐点剔除可以找出单点驱动的结果，却无法排除整次过境都受到影响。",
    )
    h += """<h2>一次过境内的速度</h2>
 <p>把每个 CCD 的 α*、δ 随机协方差投影到同一沿扫描方向。拟合 y = a + vt，积分掉每次过境的独立截距 a，共同常量偏移随之消去。误差按 97% 常规高斯与 3% 宽高斯混合，标准差在加入 3 mas 底噪后，宽分量再乘 10。枚举全部点的离群标签。自由斜率先验为零均值高斯，标准差 15 mas/s。</p>
 <h2>不同过境能否来自同一条轨迹</h2>
 <p>在给定首尾粗定位的条件下，比较四个等先验模型。固定模型的斜率全为零，原关联模型把首尾速度投影到各次扫描，混合模型对部分静止、部分自由的组合等权平均，独立模型允许每次速度不同。拆分证据为固定、混合与独立三者的平均边际似然。</p>
 <p>原关联模型包含每端每轴 150 mas 定位误差、两端符号相反的共同加速度项和每次 0.05 mas/s 独立余量。基准端点速度改变量取 0.25 mas/s。每次只改一项，另测 1、6、10 mas 底噪，1、3 mas/s 端点改变量，或 5、40 mas/s 自由斜率宽度。它只检验局部运动一致性。</p>"""
    h += fig("prior.png")
    h += """<p class="note">图中另行比较孤立移动与固定源，两者都允许同一高斯漂移项。固定星在其他窗口至少被找回一次的概率假定为 0.7，另试 0.3、0.95。错位 72 个位置、命中 k 个时，机会复现率取 p = (k + 0.5) / 73。移动与固定的复现概率分别取 p 和 0.7 + 0.3p。假定给定模型后斜率和复现独立，不能与第 1 页证据重复相乘。</p>
 <div class="call warn"><b>对 −4165652495 的影响</b>　第一次过境的漂移先验从 1 放宽至 2 mas/s 后，log₁₀ B 从 +1.57 降至 −1.18。第二次始终偏向固定源。第一处可能有真实移动源与恒星重叠，单凭现有数据无法给出经校准的天体类别概率。</div>
 <p class="note">相同质量筛选下，40 组受污染警报中 33 组有 42 次可测过境，零漂移时没有一次 log₁₀ B &gt; 3。另 76 组至少有四次过境，其中 374 / 395 次超过阈值。两组均无独立真值，不能据此推算误报率。</p></section>"""
    h += new(
        5,
        "单次运动线索　/　−4172920543",
        "一组地面短弧可以配出两条互不相容的轨道",
        "2017 年 2 月 10 日 19:38:27 UTC，Gaia 在 (178.78494°, +54.975964°) 测得 −4.011 mas/s 的沿扫描斜率。7 个合格点跨 29.16 秒。第二次过境落在反复出现的固定源附近。",
    )
    h += """<h2>替代配对也有背景星对应体</h2>
 <p>首次过境的 7″ 范围内没有 Gaia DR3 对应体，最近的 Pan-STARRS 均值源相距 2.49″。原第二处与有 100 次探测的 Pan-STARRS 源相距 0.136″，并在 7 个其他窗口复现。首次位置只有一个其他窗口返回邻近记录，不能据此排除较暗的固定星。</p>
 <p>用首次斜率在第二次扫描中查找替代位置。要求间距 1″ 至 300″、近似 G 差小于 1.2 等、沿扫描速度差小于 3 倍合成误差。排除首次扫描也有近邻的落点后仅余一处，其 DR3 近邻相距 0.046″，Pan-STARRS 近邻相距 0.111″，已有 75 次探测。没有足够证据改配。</p>
 <h2>用地面观测及一次过境拟合，再预测另一次过境</h2>"""
    g = pd.read_csv(R / "heldout.csv").sort_values(
        ["tag", "visit"], ascending=[False, True]
    )
    h += table(
        ["G96 地面短弧", "参与拟合的过境", "多体 χ²/ν", "地面 RMS", "留出位置偏差"],
        [
            (
                ("ITF · " if a.tag.startswith("Y") else "MPC · ") + a.tag,
                "第 " + str(a.visit) + " 次",
                number(a.nbody_reduced, 3),
                number(a.rms_ground_arcsec, 2) + "″",
                number(a.miss_arcsec, 1) + "″",
            )
            for a in g.itertuples()
        ],
    )
    h += """<p class="note">两组均为 2017 年 2 月 8 日 G96 的 4 个测量，覆盖 20.39 分钟。用 DE440s 的太阳与八大行星系统做质心积分，迭代光行时，拟合六维初始状态。末列为最佳解的角距，未把局部最优解当作完整预测分布。</p>
 <h2>三项交叉检验</h2>
 <p><b>联合拟合。</b> 加入两次 Gaia 过境后，YCB46B4 的初筛 χ²/ν 升至 3,185。原有两处位置无法与该短弧共同构成可信轨迹。</p>
 <p><b>错位对照。</b> 将两组地面观测整体旋转偏移 2′、10′、30′，每个尺度取 16 个方向，分别与两次过境重拟合。小于 3 的 χ²/ν 共出现 171 / 192 次，其中前两个尺度为 128 / 128。这里只测试局部简并，不能外推为全天假阳性率。</p>
 <p><b>已知天体。</b> K16Y31V 对应 2016 YV31。JPL Horizons 在 G96 站心的四次预测与地面测量相差 0.35″ 至 0.63″，在 Gaia 位置的两次预报却与候选相差约 4.48°。这是一例可核验的偶然配对。</p>
 <div class="call">建议保留 transit_id 66409161580277857。优先寻找独立时刻的二维位置和第二段短弧。当前证据不足以将 YCB46B4 指认为该次过境的地面对应体。</div></section>"""
    h += new(
        6,
        "档案与复现　/　覆盖边界",
        "哪些观测已经检索，哪些仍无约束？",
        "扫描与轨迹搜索以本次保存的数据快照为准。搜索半径、时间范围、地面站、资料发布选择和星等限制都会影响能否检出。",
    )
    h += """<h2>Gaia 星场复现与外部星表</h2>
 <p>以原 17 次扫描及指令扫描定律选出的 48 个额外时段为中心，提取同视场前后 95 秒内的非虚拟探测。原时段搜索半径 300″，额外时段 15″。65 个窗口中 62 个返回数据，得到 127,497 个不同的星载探测 ID。3 个空窗口属于 −4167693455。</p>
 <p>17 处中有 11 处在其他窗口的 0.5″ 内复现，12 处在 0.5″ 内有 DR3 对应体。各位置按 4″、7″、10″ 半径、每圈 24 个方向错移后，70 / 1,224 处命中。拥挤度差异很大，不能用全局比例代替单场概率。DR3 有自行时传播到观测年，未改正视差。</p>
 <h2>MPC 观测与已知轨道</h2>"""
    h += table(
        ["资料", "读取行数", "位置与观测配对", "单次拟合", "整组拟合", "整组通过"],
        [
            ["ITF", "8,940,914", "22", "4", "2", "0"],
            ["UnnObs", "25,956,436", "107", "32", "18", "0"],
            ["CmtObs", "1,617,288", "79", "24", "12", "0"],
        ],
    )
    h += (
        '''<p>各过境前后 7 天内取近似角距小于 5° + 0.7° × 相隔天数的地面记录，同站同标识同夜至少两点、跨度至少 3 分钟。距离先搜 0.05 至 8 au、视向速度 ±100 km/s，地面误差取每轴 0.8″。60 次单过境试配有 4 次 χ²/ν &lt; 3，32 次整组试配均未通过。只有 4 组有可试配短弧，−4165652495 无可试配段。</p>
 <p>MPCORB 中 1,602,934 条合格椭圆轨道先按两体传播至每组中点，5° 内再作多体回推。最近名义位置相距 76.2″。对 −4165652495，Horizons 复核的 2026 RW172 相距 259″ 和 270″。未完整扫描 NumObs，未传播全部轨道协方差，无法排除全部已知天体。</p>
 <h2>地面图像与复现入口</h2>
 <p>ZTF 的八个 8° 查询框内无同期返回。Pan-STARRS 四个可查天区同期未返回探测，其中一处超时后缩至 0.05°。另查 SkyMapper DR4 测光及 NOIRLab 0.8° 影像索引。−4168496208 天区达到 10,000 条返回上限，前后 7 天内找到 5 次 DECam 曝光。仅取得 4 月 5 日 Y 波段图像，原位置孔径通量高于 80 个对照孔径的中位数约 24 个稳健尺度。其余四张返回 HTTP 500，无法从单张图验证运动。</p>
 <p class="note">数据来自 ESA / Gaia / DPAC、CDS VizieR、MAST、SkyMapper、IRSA、NOIRLab（2017A-0210）、MPC 与 NASA / JPL。<a href="'''
        + url
        + '''">代码与查询记录</a>　·　<a href="'''
        + url.replace("/tree/", "/blob/")
        + """/results/Gaia_ISO_8_sources.csv">逐过境结果</a>　·　在 interstellar-objects 目录运行 <span class="mono">bash phase2/replay.sh</span>。随后附原版七页，保留当时的筛选与 1I、2I 回溯结果，页码重新起算。</p></section>"""
    )
    pdf = HTML(
        string='<html lang="zh-CN"><meta charset="utf-8"><style>'
        + css
        + "</style><body>"
        + h
        + "</body></html>"
    ).write_pdf()
    doc = fitz.open(stream=pdf, filetype="pdf")
    titles = []
    for i, p in enumerate(doc):
        tx = p.get_text().splitlines()
        print(i + 1, len(tx), tx[:2], tx[-5:])
        titles.append([1, tx[1] if len(tx) > 1 else "Review", i + 1])
    old = fitz.open(B / "Gaia_DR4_ISO_CN.pdf")
    titles.append([1, "附录 · 原始 1,957 组短弧与 1I、2I 回溯", len(doc) + 1])
    doc.insert_pdf(old)
    doc.set_toc(titles)
    doc.set_metadata(
        {
            "title": "Gaia DR4 星际天体搜寻 · 八组优先短弧的逐 CCD 复核",
            "subject": "短弧关联、背景污染、贝叶斯证据与地面检索",
        }
    )
    doc.save(P / "Gaia_DR4_ISO_CN.pdf", garbage=4, deflate=True)
    assert len(doc) == 13


if __name__ == "__main__":
    build()
