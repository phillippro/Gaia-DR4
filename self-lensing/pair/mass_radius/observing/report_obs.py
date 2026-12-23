"""Generate the Chinese observing study followed by the preserved earlier analyses."""

from pathlib import Path
import argparse, sys, subprocess, tempfile
import fitz
import pandas as pd
import numpy as np
from weasyprint import HTML
from calendar_cn import minute

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
import pair_report as pair
from pair_report import table, kpi, image
from figures import plt, navy, teal, amber, finish

url = "https://github.com/phillippro/Gaia-DR4/tree/main/self-lensing/pair/mass_radius/observing"
css = (
    pair.style
    + """
h1{font-size:27px}h2{margin:14px 0 6px}p{margin:6px 0 8px}
.lead{margin:0 0 12px}.note{font-size:12.6px}
.tight th,.tight td{font-size:12.6px;padding:4.2px 6px}
.half th,.half td{font-size:12.6px;padding:4px 6px}
.half td:nth-child(4),.half th:nth-child(4){text-align:left;border-left:3px solid white;padding-left:13px}
.eq{font-size:14px}
"""
)
out = here / "results"


def read(key, folder=out):
    return pd.read_csv(folder / (key + ".csv"))


def plan():
    fig, (a, b) = plt.subplots(
        2,
        1,
        figsize=(9.35, 3.35),
        sharex=True,
        gridspec_kw={"height_ratios": [1, 1.15]},
    )
    t = np.linspace(-130, 130, 1200)
    a.axvspan(-59, 59, color="#eaf4f3")
    for depth, c, l in [(0.736, teal, "0.91"), (0.0122, amber, "1.54")]:
        a.plot(
            t,
            1 - depth * np.clip((60 - np.abs(t)) / 2.3, 0, 1),
            c=c,
            lw=2,
            label=l + r" R$_{\oplus}$",
        )
    a.set_ylim(0.12, 1.12)
    a.set_yticks([0.25, 0.5, 0.75, 1])
    a.set_ylabel("归一化流量")
    a.legend(loc="center", ncol=2)
    for i, cs in enumerate([[-96, 0, 96], [-109, -13], [-58.5]]):
        for center in cs:
            for m in center + np.arange(-7, 8) * 2.6:
                color = navy if abs(m) >= 73 else teal if abs(m) <= 44 else "#ccdae1"
                b.barh(i, 2, 0.55, left=m - 1, color=color)
    b.set_yticks([0, 1, 2], ["三轨", "两轨", "一轨"])
    b.set_xlabel("相对预测次食中心的时间（分钟）")
    b.set_xticks([-120, -96, -72, -45, 0, 45, 72, 96, 120])
    for k in [-72, -45, 45, 72]:
        b.axvline(k, color="#9fb5bd", lw=0.75, ls=":")
    for ax in [a, b]:
        ax.set_xlim(-133, 133)
    fig.subplots_adjust(left=0.092, right=0.98, top=0.97, bottom=0.18, hspace=0.12)
    return finish(fig)


def originfig():
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.25, 2.96), sharey=True)
    p = read("hst_precision")
    for x, b in zip([ax, ax2], ["F150LP", "F225W"]):
        data = p[
            p.band.eq(b)
            & p["mode"].isin(["posterior", "co25", "co50", "co75", "co100"])
        ]
        for name, c, l in [("compact", teal, "紧致解"), ("large", amber, "大半径解")]:
            t = np.arange(5) * 25
            x.fill_between(
                t, data[name + "16"] * 100, data[name + "84"] * 100, color=c, alpha=0.15
            )
            x.plot(t, data[name + "50"] * 100, lw=2, marker="o", ms=4, color=c, label=l)
        x.set_title(b, fontsize=11, color=navy, fontweight="bold")
        x.set_xticks(t)
        x.set_xlabel("额外紫外光的被遮比例（%）")
        x.grid(axis="y", alpha=0.22)
        x.set_ylim(-3, 104)
    ax.set_ylabel("次食深度（%）")
    ax.legend(loc="lower right", fontsize=9)
    fig.subplots_adjust(left=0.079, right=0.99, top=0.865, bottom=0.205, wspace=0.09)
    return finish(fig)


def groundfig():
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.25, 3.1))
    v = read("fixed", here / "tianyu").query(
        'schedule=="seven" and red==100 and common==50'
    )
    w = read("increments", here / "tianyu").query('strategy=="by_information"')
    for key, col, l in [
        ("known", navy, "固定轨迹"),
        ("fixedR", teal, "固定半径"),
        ("posterior", amber, "完整后验"),
    ]:
        x = w[w.case.eq(key)]
        z = v[v.case.eq(key)]
        a.plot(x.n, x.d, marker="o", color=col, ms=4, label=l)
        b.plot(z.white, z.power3_min * 100, marker="o", color=col, ms=3)
    a.axhline(3, color="#789ba4", ls="--", lw=1)
    b.axhline(95, color="#789ba4", ls="--", lw=1)
    a.set_xlabel("按预期信息量依次加入的夜数")
    a.set_xticks(range(1, 8))
    a.set_ylabel("分离度 d")
    b.set_xlabel("每 5 分钟白噪声（ppm）")
    b.set_ylabel("七晚 3σ 功效（%）")
    b.set_ylim(0, 104)
    a.legend(loc="upper left", fontsize=8.5)
    a.set_ylim(1.4, 5.15)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.2, wspace=0.26)
    return finish(fig)


def build():
    pages = []

    def page(tag, title, text):
        pages.append((tag, title, text))

    page(
        "01   /   OBSERVING STRATEGY",
        "TIC 63082902　怎样区分两种白矮星半径？",
        f"""
    <p class="lead"><b>优先争取 HST 三轨远紫外次食，天语连续跟踪前合相。</b> 若额外紫外光的被遮比例未知但跨次食稳定，建议加做三轨近紫外。按冷湖后四晚可用的情景，双波段与天语合用，对 0.91 与 1.54 个地球半径的两套指定模型，达到 3σ 区分的模拟概率约 95.4%。计入半径后验宽度后约为 93.8%。</p>
    {kpi([("0 / 5", "GALEX 访问落入次食"), ("2 + 1", "HST 最少两轨，建议三轨"), ("7", "冷湖完整脉冲机会"), ("380 ppm", "两组光学峰值之差")])}
    <h2>HST 第一轮如何放置曝光</h2>
    {image(plan())}
    <p class="note">上图为 F150LP 预期食深示意，假定额外紫外光源一直可见。下图每条短线是一帧 120 秒曝光。深蓝为食外，绿色为全食，浅灰为避开接触时刻而舍弃的帧。这里的“轨”均指 HST 绕地一圈。</p>
    <p><b>为何需要独立观测。</b> 之前的 TESS 像素差分在相同时间窗内测得 1,683 ppm，经验散布 208 ppm，主解前向预测约 927 ppm。下文给出的 1,199 与 819 ppm 是天语通带的中心峰值，不能直接和该窗口均值比较。若实测超出两组预报，应同时检验两组模型是否失效。</p>
    <h2>如何解读一次深食</h2>
    <p>已有紫外档案没有覆盖次食。较小、较热的白矮星可以提供大部分远紫外光，较大、较冷的解需要另一处紫外光源。测量次食可以直接分离被遮的光。若另一光源也一起消失，深食对半径的判别力会大幅下降。</p>
    <aside><b>建议两项观测配对。</b> 天语在 2027 年 11 月 25 日 01:02 至 04:26（北京时间）连续测光。HST 可优先核查 11 月 30 日 00:11（UTC）的次食。两者相隔约五天，便于检查活动状态。所有日期均为预测，尚未排程。</aside>
    <p class="note">本次更新共 8 页。第 2 页为档案核验，第 3–5 页为 HST 模拟与窗口，第 6–7 页为天语，第 8 页为联合检验。此前的质量半径分析、双目标复核及全样本报告依次附后，分册页码独立。<a href="{url}">代码与数据</a>　·　<a href="{url.replace("/tree/", "/blob/")}/results/TIC63082902_Windows_2027_2028.csv">完整观测日历</a></p>""",
    )
    a = read("archive_phase").query('model=="native"')
    rows = []
    for _, g in a.groupby("start_utc", sort=True):
        v = g.set_index("band")
        f = v.loc["FUV"]
        n = v.loc["NUV"]
        rows.append(
            [
                f.start_utc[:10],
                pd.Timestamp(f.start_utc).round("s").strftime("%H:%M:%S")
                + " – "
                + pd.Timestamp(f.end_utc).round("s").strftime("%H:%M:%S"),
                f"{int(f.exptime_s)} / {int(n.exptime_s)}",
                f"{f.dt50_h:+.2f}",
                f"{f.dt025_h:+.2f} 至 {f.dt975_h:+.2f}",
                "热区" if f.artifact else "无",
            ]
        )
    page(
        "02   /   ARCHIVE CHECK",
        "没有找到覆盖次食的紫外曝光",
        f"""
    <p class="lead">截至 2026 年 12 月 23 日，最近的一次 GALEX 访问仍在次食中心之后 <b>36.77 小时</b>。HST 和 Swift/UVOT 的可查视场均未包含目标。</p>
    {
            table(
                "档案|核查方法|与目标的关系",
                [
                    [
                        "HST",
                        "ESA 点查询和 5″ 圆，MAST 邻近 398 条产品",
                        "均未覆盖，最近足迹边缘距 11.81′",
                    ],
                    [
                        "Swift/UVOT",
                        "HEASARC 曝光日志 182 行、19 个观测号",
                        "最近指向距 24.18′，视场半对角 12.02′",
                    ],
                    [
                        "GALEX",
                        "8 个相交观测号中排除 3 个合成产品",
                        "5 次独立访问，双通带共 10 组曝光",
                    ],
                ],
                "left compact",
            )
        }
    <p class="note">Gaia DR4 668547707285277440，ICRS 117.99048135°、+18.12637642°。自行回推后，GALEX 五次单访源匹配均在 0.55″ 内。Swift 的 MAST 最近足迹也在 13.86′ 外。未覆盖不提供通量上限。</p>
    <h2>GALEX 单次访问与最近次食</h2>
    {table("日期 UTC|起止 UTC|F / N 秒|Δt 小时|Δt 的 95% 区间|F 标记", rows, "tight")}
    <p class="note">F 和 N 分别为 FUV 与 NUV。起止列展示 FITS 主头 UTC 时刻到整秒，积分列记录有效曝光。Δt 是曝光中点减最近次食中心，采用主解。两次 FUV 的 256 标记提示探测器热区，仍可用于时间核验。</p>
    <h2>将时刻不确定性传回历史曝光</h2>
    <p>使用 EXPSTART 至 EXPEND 的整个区间。UTC 经地心光行时改正转成 BJD<sub>TDB</sub>，再与每个轨道样本的第一、第四接触时刻比较。2008 年 1 月 25 日长曝光对应的最近次食中心为 1 月 23 日 19:20 UTC，主解的 95% 区间为 18:57–19:44。</p>
    <p>在紧致、大半径和允许额外远紫外的三组解中，分别检查 2,400、600 和 600 行后验。所有样本均无时间交叠，最近的曝光边缘仍相距 34.50 小时。该检验以恒定周期为前提，未拟合长期周期变化或未知第三体。</p>
    <aside><b>已有紫外点的用途。</b> 这五次访问可约束食外能谱与变光。两次观测亮度的差异无法直接当作次食深度。结论仅覆盖可检索的档案元数据与核查到的产品。</aside>
    <p class="note"><a href="{
            url
        }/archive">查询语句、快照及 FITS 链接</a>　·　<a href="{
            url.replace("/tree/", "/blob/")
        }/results/archive_phase.csv">逐带相位表</a>　·　<a href="https://hst.esac.esa.int/ehst/">ESA Hubble</a>　·　<a href="https://heasarc.gsfc.nasa.gov/docs/swift/about_swift/uvot_desc.html">UVOT 视场</a>　·　<a href="https://mast.stsci.edu/">MAST</a></p>""",
    )
    page(
        "03   /   HST PERFORMANCE",
        "两轨可测食深，三轨能检查基线漂移",
        f"""
    <p class="lead">若额外紫外光不被遮，单次食的两条食外基线很有价值。建议首选 ACS/SBC F150LP，争取单次<b>食深误差不超过 2 个百分点</b>，并把每轨残差控制在食外流量的 1% 左右。</p>
    <h2>指定半径下的预报与精度要求</h2>
    {
            table(
                "通带|0.91 R⊕ 食深|1.54 R⊕ 食深|3σ 要求|5σ 要求",
                [
                    [
                        "F150LP",
                        "73.6% [68.7, 77.9]",
                        "1.22% [0.76, 2.09]",
                        "≤14.98",
                        "≤9.80",
                    ],
                    [
                        "F225W",
                        "41.9% [37.2, 47.1]",
                        "8.44% [5.59, 11.9]",
                        "≤5.97",
                        "≤3.33",
                    ],
                ],
            )
        }
    <p class="note">方括号为第 16–84 百分位，后两列为满足双向功效均达 95% 时允许的 1σ 食深误差，单位为百分点。两个模型沿用原联合解，用宽 0.018 R⊕ 的高斯核选取目标半径附近样本，再按指定半径更新重力与光通量。温度中位数约 11,608 和 7,609 K。没有在固定半径下重新采样。</p>
    <h2>每次次食能取得多少有效信息</h2>
    {
            table(
                "相机和通带|每轨曝光|一轨可用率|两轨 σ|三轨 σ|三轨 5σ 功效¹",
                [
                    ["ACS/SBC F150LP", "15 × 120 秒", "8.4%", "1.89", "1.64", ">99.9%"],
                    ["WFC3/UVIS2 F225W", "8 × 150 秒", "0%", "1.44", "1.25", "99.1%"],
                ],
            )
        }
    <p class="note">σ 为两组中较大的食深误差中位数，单位为百分点。¹ 最后一列保留完整后验宽度，固定半径情形两通带均超过 99.9%。计数率按响应曲线和孔径积分估计，F150LP 约 7.6 / 7.3 计数每秒，F225W 约 220 / 219 电子每秒。每帧食外散粒及探测器误差约 3.4% 与 0.56%。</p>
    <h2>为何不依赖单轨</h2>
    <p>一次次食约两小时。模拟每轨可用约 50 分钟，计入导星与读出。曝光序列中心相对预测食中为单轨 −58.5 分钟，两轨 −109、−13 分钟，三轨 −96、0、+96 分钟。仅保留整帧位于中心 ±45 分钟之内或 ±72 分钟之外的点，食内外至少各两帧。单轨横跨入食的方案很难同时满足两项条件。</p>
    <p>从 26 个优选机会及相关星历样本抽取相位，每种组合每个真模型模拟 2 万次。整组偏移均匀分布于 ±12 分钟，独立坏帧率 2%，计入泊松背景、读噪、补光和每轨 1% 的独立加性残差，按 1 − 食内均值 / 食外均值恢复深度。</p>
    <aside><b>放宽调度后的风险。</b> 偏移扩大到 ±48 分钟，三轨仍能估食深，但两侧都留基线的比例降至约 80% 和 72%。若每轨残差增至 3%，三轨 F225W 的完整后验 5σ 功效仅约 63%。</aside>
    <p class="note"><a href="{
            url
        }/instrument">仪器响应、红漏与曝光预算</a>　·　<a href="{
            url.replace("/tree/", "/blob/")
        }/results/hst_power.csv">全部模拟</a>。这些数值是计划估算，尚未用 STScI ETC 及 APT 验证。</p>""",
    )
    page(
        "04   /   ORIGIN OF THE ULTRAVIOLET LIGHT",
        "额外紫外光来自哪里，决定了食深的含义",
        f"""
    <p class="lead">相同的食外紫外亮度可以由两种光源组合产生。白矮星完全进入主星背后时，只有随它一起消失的流量能直接从光变中分离。</p>
    <div class="eq">食深 D = (F<sub>WD</sub> + η F<sub>extra</sub>) / (F<sub>主星</sub> + F<sub>WD</sub> + F<sub>extra</sub>)</div>
    {image(originfig())}
    <p class="note">曲线和阴影为完整后验的中位数和 16–84 百分位。η 表示额外紫外分量中随白矮星一起被遮住的比例。η = 0 可代表主星活动，η = 1 可代表紧邻白矮星的发光区。模型只计算全食平台，未拟合扩展区的入食轮廓。</p>
    <h2>两次各三轨的访问能带来什么</h2>
    {
            table(
                "额外紫外光的假设|F150LP 正确率|F225W 正确率|联合正确率|联合 3σ 功效",
                [
                    ["始终可见", ">99.9%", ">99.9%", ">99.9%", ">99.9%"],
                    ["η 未知，跨访问相同", "83.8%", "66.5%", "96.8%", "85.8%"],
                    ["η 未知，两次各自独立", "83.8%", "66.5%", "88.1%", "0.85%"],
                    ["全部被遮", "50.2%", "50.8%", "50.8%", "0.15%"],
                ],
                "compact",
            )
        }
    <p>未知 η 按 0–1 均匀分布作压力测试。表内为完整后验，等先验分类正确率取两类平均，功效取两个检验方向的较低值。若每次的 η 都能改变，大半径解也容易产生深食，使另一侧难以被高显著性排除。两次应尽量相邻，并监测耀斑和食外颜色。</p>
    <h2>通带效应也会稀释次食</h2>
    <p>F150LP 在 1800 Å 以红仍有响应。紧致解中额外近紫外光贡献约 2 计数/秒，波长超过 4000 Å 的光学红漏仅约占 0.26%。将额外分量的光谱分界从 1750 Å 移至 1850 Å，紧致解的 F150LP 食深中位数约从 63% 变到 83%。因此应优先测量差分光谱或补足第二颜色。</p>
    <p class="note">以 GALEX 两带锚定白矮星通量，带内以普朗克斜率插值，主星采用 CK04。额外分量用两段常数 Fν 近似。分界变化仅检验谱形敏感性。若发现明显谱线或相位外起伏，应重做卷积。<a href="{
            url
        }/instrument">模型与响应曲线</a></p>""",
    )
    q = read("back").query("priority=='preferred'").reset_index(drop=True)

    def short(v):
        return [
            minute(v.mid_utc)[2:].replace("-", "/"),
            f"{v.min_sun_deg:.0f}°",
            f"{v.min_moon_deg:.0f}°",
        ]

    picks = [short(q.iloc[i]) + short(q.iloc[i + 13]) for i in range(13)]
    page(
        "05   /   HST CALENDAR    ·    UTC",
        "26 次值得优先交给 HST 排程核查的次食",
        f"""
    <p>从北京时间 2026 年 12 月 24 日至 2028 年 12 月 23 日共 71 次次食。按目标前后 3 小时内的最小日距，25 次低于 60.3°。其余 46 次中，6 次月距低于 20° 需复核，14 次备选。下列 26 次为日距大于 90° 且月距大于 45° 的优选，后两项为本研究的筛选偏好。</p>
    {
            table(
                "食中 UTC（年/月/日）|日距|月距|食中 UTC（年/月/日）|日距|月距",
                picks,
                "half",
            )
        }
    <h2>优先核查的三轨组合，以下全部为 UTC</h2>
    {
            table(
                "食中日期|食中 95% 范围|保守全食区间|食前 / 食中 / 食后序列中心",
                [
                    [
                        "2027-11-30",
                        "00:03–00:19",
                        "前日 23:21–00:59",
                        "前日 22:35 / 00:11 / 01:47",
                    ],
                    [
                        "2027-12-10",
                        q.loc[q.cycle == 144, "mid025_utc"].iat[0][-5:]
                        + "–"
                        + q.loc[q.cycle == 144, "mid975_utc"].iat[0][-5:],
                        minute(q.loc[q.cycle == 144, "safe_total_start_utc"].iat[0])[
                            -5:
                        ]
                        + "–"
                        + minute(q.loc[q.cycle == 144, "safe_total_end_utc"].iat[0])[
                            -5:
                        ],
                        "05:44 / 07:20 / 08:56",
                    ],
                    [
                        "2028-01-20",
                        "11:49–12:06",
                        "11:08–12:46",
                        "10:22 / 11:58 / 13:34",
                    ],
                    [
                        "2028-11-24",
                        "10:50–11:09",
                        "10:11–11:46",
                        "09:24 / 11:00 / 12:36",
                    ],
                ],
                "compact",
            )
        }
    <p class="note">全食区间从两解中较晚的第二接触 97.5% 分位至较早的第三接触 2.5% 分位。表中给出科学曝光序列的中心，排程需前置导星和仪器准备。可尝试相邻的 11 月 30 日与 12 月 10 日各测一个通带。</p>
    <aside><b>以上仅为几何机会。</b> HST 的地球遮挡、导星、姿态和南大西洋异常区仍待 APT 核查，SBC 需全轨避开异常区。绝对时间通常只能在约十周内落实。申请前还需按耀斑最亮状态检查目标和全视场的亮源安全性。</aside>
    <p class="note"><a href="https://hst-docs.stsci.edu/hsp/hst-general-science-policies/reduced-gyro-mode-tips-and-resources">STScI 减陀螺模式调度</a>　·　<a href="https://hst-docs.stsci.edu/hsp/the-hubble-space-telescope-primer-for-cycle-35/hst-primer-orbital-constraints">轨道限制</a>　·　<a href="https://hst-docs.stsci.edu/acsihb/chapter-7-observing-techniques/7-2-sbc-bright-object-protection">亮源保护</a>　·　<a href="{
            url.replace("/tree/", "/blob/")
        }/results/back.csv">71 次次食星历</a></p>""",
    )
    page(
        "06   /   TIANYU PHOTOMETRY",
        "天语能检出脉冲，区分半径需要更强约束",
        f"""
    <p class="lead">较小的白矮星遮光较少，因此会产生较强的净增亮。本次注入包含有限源、白矮星遮挡与光稀释，临边昏暗以 Kepler 通带近似。按目前两组预测，天语观满七晚时，检出脉冲的概率很高，但现有几何、主星半径与临边昏暗误差会限制半径判别。</p>
    {
            table(
                "七晚的假设|峰值中位数 / ppm|分离度 d|正确率¹|3σ 功效|5σ 功效",
                [
                    [
                        "几何和时刻已知",
                        "1,209 / 802",
                        "4.56",
                        "98.9%",
                        "94.1%",
                        "33.2%",
                    ],
                    [
                        "仅传播合相时刻",
                        "1,209 / 802",
                        "4.43",
                        "98.5%",
                        "91.3%",
                        "16.7%",
                    ],
                    [
                        "指定半径，其余抽样",
                        "1,199 / 819",
                        "2.83",
                        "91.6%",
                        "41.5%",
                        "1.26%",
                    ],
                    ["两组完整后验", "1,200 / 847", "2.51", "89.2%", "30.9%", "1.03%"],
                ],
                "compact",
            )
        }
    <p class="note">¹ 以两个预测均值的中点分类，列出较差方向。d 为均值差除以两类平均方差的平方根。假定每晚 30 分钟相关尺度的红噪声 100 ppm，共同振幅误差 50 ppm。完整后验中，对零脉冲的 5σ 检出概率在紧致解下超过 99.99%，大半径解约 99.7%。</p>
    {image(groundfig())}
    <p class="note">左图按预期信息量加入夜次，采用逐点噪声。右图固定七晚的实际时间窗和红噪声，改变每个 5 分钟点的白噪声。虚线分别为 d = 3 与 95% 功效。仅有 d = 3 远不足以保证 95% 的试验达到 3σ。</p>
    <h2>需要提高哪些精度</h2>
    <p>指定两种半径并传播其他参数后，七晚要达到 d = 3 需约 <b>341 ppm / 5 分钟</b>，后四晚约 182 ppm。两种排法均未达到 95% 的 3σ 功效。若仅将各晚线性基线放宽为二次，七晚 d 会降至 1.84。改用完整脉冲形状的留出检验得到 d ≈ 2.87。</p>
    <aside><b>可验证的改进目标。</b> 如外部资料把预测振幅散布减半，红噪声和共同误差降到 50、20 ppm，七晚每 5 分钟白噪声 400 ppm 可达到约 95.4% 的 3σ 功效。若散布降至原来的四分之一，5σ 同等功效需约 303 ppm。两者均为假设性改进。</aside>
    <p class="note">假定所有轨迹已知，理想每晚 220 分钟且白噪声 400 ppm、红噪声 100 ppm、共同误差 50 ppm，3σ 和 5σ 的 95% 功效分别需 5、21 晚。保留当前物理散布时，测试到 64 个相同窗口也未达标。<a href="{
            url
        }/tianyu">计算表</a></p>""",
    )
    n = read("nights", here / "tianyu")
    front = read("front").set_index("cycle")
    vals = []
    for v in n.itertuples():
        r = front.loc[v.cycle]

        def clock(time):
            return (
                "前日 "
                if time[:10] < v.mid_cst[:10]
                else "次日 "
                if time[:10] > v.mid_cst[:10]
                else ""
            ) + time[-5:]

        vals.append(
            [
                v.mid_cst[:10],
                r.mid025_cst[-5:] + "–" + r.mid975_cst[-5:],
                clock(v.start_cst) + "–" + clock(v.end_cst),
                f"{r.alt_mid_deg:.0f}°",
                f"{r.moon_dist_deg:.0f}°",
                f"{v.white_med:.0f}",
            ]
        )
    page(
        "07   /   LENGHU    ·    UTC+8",
        "天语可完整覆盖的七晚　｜　北京时间",
        f"""
    <p class="lead">冷湖站心计算要求星高至少 30°、太阳高度不超过 −18°。71 次前合相中，7 次可覆盖脉冲的预测时间包络，另 7 次只有部分覆盖。下面列出完整机会，未扣除云、停机和其他排程。</p>
    {table("中心日期|中心 95% 区间|建议连续测光时段|星高|月距|白噪声¹", vals, "tight")}
    <p class="note">¹ 白噪声为每 5 分钟的预估中位数，单位 ppm。跨午夜时用中心日期标记。2027 年 1 月、2 月与 2028 年 12 月可留出前后各约 45 分钟的基线。2027 年 2 月月距过小，应预备增亮天光测试。</p>
    <h2>只有四晚能用时</h2>
    <p>若相机在 2027 年春季后才能稳定运行，优先保留 <b>2027 年 11 月 25 日和 2028 年 12 月 10 日</b>。前者月亮已落下，后者高度和基线最好。另补 2027 年 10 月 25 日、2028 年 4 月 6 日。其中 4 月 6 日的后侧基线最短，宜联合其他经度。</p>
    <p>后四晚指定半径模型 d = 2.54，3σ 功效 30.5%，正确率 89.3%。完整后验给出 d = 2.27，3σ 功效 22.7%，正确率 86.9%。建议按时覆盖基线，以食外段与同亮度对照星估计低频变光，保留原始像素、背景和质心记录。</p>
    <h2>如何在第一晚验收测光精度</h2>
    <p>按 1 米口径、400–850 nm、总效率 30%、五颗同亮参考星和 90% 曝光占空比估算。主试验每 5 分钟叠加 90 帧 3 秒，若改为 900 帧 0.3 秒，七晚白噪声范围从 407–553 变为 410–556 ppm。维持同一占空比时，3σ 功效变化不足 0.3 个百分点。读出、饱和和闪烁应先实测。</p>
    <p>同时比较 1、5 与 30 分钟差分残差，检查天空、视宁度、色差和像位相关性。按相同掩膜处理无脉冲夜，盲注入两套模板。若活动或系统残差明显大于假设，应据实下调预期功效。</p>
    <aside><b>专门连续跟踪。</b> 七晚共 284 个完整 5 分钟点，合计 23 小时 40 分钟。常规每小时一次的巡天采样无法达到上述信息量。</aside>
    <p class="note"><a href="https://arxiv.org/abs/2404.07149">天语设计</a>　·　<a href="https://academic.oup.com/mnras/article/452/2/1707/1067913">大气闪烁</a>　·　<a href="{url}/tianyu">噪声模型与有限源注入</a>　·　<a href="{url.replace("/tree/", "/blob/")}/results/front.csv">71 次前合相星历</a></p>""",
    )
    both = read("combined").query("band=='both' and amp_step==24")
    rows = []
    for dur in ["late", "seven"]:
        for nf, nn in (
            [(2, 2), (3, 2), (3, 3), (6, 3), (3, 6), (6, 6)]
            if dur == "late"
            else [(2, 2), (3, 3), (6, 6)]
        ):
            df = both.query(
                "schedule==@dur and n_F150LP==@nf and n_F225W==@nn"
            ).set_index("mode")
            rows.append(
                [f"{nf} + {nn}", "4 晚" if dur == "late" else "7 晚"]
                + [
                    f"{df.loc[k, m] * 100:.1f}%"
                    for k in ["fixedR", "posterior"]
                    for m in ["power3", "power5"]
                ]
            )
    page(
        "08   /   COMBINED TEST",
        "联合检验与建议申请的轨道数",
        f"""
    <p class="lead">若额外紫外分量有一部分被遮住，且被遮比例在不同次食间稳定，<b>建议先做 3 + 3 轨</b>。只有后四晚天语数据时，增加一次三轨 F150LP 访问对完整后验更有帮助。</p>
    {table("远紫外 + 近紫外¹|天语|指定半径 3σ|指定半径 5σ|完整后验 3σ|完整后验 5σ", rows, "tight")}
    <p class="note">¹ F150LP 与 F225W 分属不同次食，每个“6”表示两次三轨访问。表列单侧拒绝错误模型的较低方向功效，条件为排程成功、η 均匀分布于 0–1 且跨通带不变、各次测量噪声独立。单次两轨的食深误差为 1.90、1.45 个百分点，三轨为 1.65、1.26。重复访问按理想平方根缩减。</p>
    <h2>申请与判据</h2>
    <p>后四晚加 3 + 2 轨在指定半径下约为 95%，换网格为 94.9%，而且近紫外少一侧基线。3 + 3 轨更便于检查漂移。若需要覆盖两解的全部宽度，6 + 3 轨在两种网格上达到约 95.1%–95.3%。即使 12 轨与七晚全部实现，仍达不到 95% 的 5σ 功效。这些边界结果对活动和先验敏感。</p>
    <p>第一轮应同时比较两侧基线和多色光变。如果额外光源变化，应先用相位分辨光谱或同步测光确定其归属。单一食深不能独立给出几何半径。全食差分谱可结合视差、大气模型和动力学质量估计半径，进而检验自透镜遮挡。</p>
    <h2>数值方法与适用范围</h2>
    <p>联合检验对同一后验行计算两种紫外深度和各晚脉冲振幅，保留物理协方差。沿 η 积分并卷积观测噪声后，用预测似然比检验两方向。3σ 和 5σ 分别取错误模型单侧尾概率 1.35 × 10⁻³ 与 2.87 × 10⁻⁷，均依赖模型外推，未用真实数据校准极端尾部。</p>
    <p class="note">主解周期 10.2985802 天。次食与前合相的参考时刻分别为 3266.815246 和 3271.880096（BJD<sub>TDB</sub> − 2457000），已计入双星内部一阶光行时，按样本逐行外推。中心区间取两解 95% 范围的外包络。HST 采用地心近似，天语采用 93.8961° E、38.6068° N 和海拔 4200 米。未来极移、闰秒与轨道漂移需在执行前更新。</p>
    <p class="note"><a href="{url}/">复算与使用说明</a>　·　<a href="{url.replace("/tree/", "/blob/")}/results/combined.csv">联合功效表</a>　·　<a href="{url.rsplit("/", 1)[0]}">联合拟合</a>。以下各部分保留此前原文，观测窗口和时标以本次更新为准。</p>""",
    )
    text = (
        '<!doctype html><html lang="zh"><head><meta charset="utf-8"><style>'
        + css
        + "</style></head><body>"
    )
    for j, (tag, title, contents) in enumerate(pages, 1):
        text += f"<section><header><span>{tag}</span>GAIA DR4　 /　 TIC 63082902</header><main><h1>{title}</h1>{contents}</main><footer><span>{j:02d}　 /　 08</span>双星自透镜　　 /　　 紫外次食与天语联合观测　　 ·　　 2026.12.23</footer></section>"
    return HTML(string=text + "</body></html>").render(), [p[1] for p in pages]


def render(main, old, dest, titles):
    doc = fitz.open(stream=main, filetype="pdf")
    assert len(doc) == 8
    with fitz.open(old) as earlier:
        assert len(earlier) in (25, 26)
        doc.insert_pdf(earlier)
        doc.set_toc(
            [[1, "TIC 63082902 的紫外次食与天语观测", 1]]
            + [[2, k, j] for j, k in enumerate(titles, 1)]
            + [[t[0], t[1], t[2] + 8] for t in earlier.get_toc()]
        )
    doc.set_metadata(
        dict(
            title="TIC 63082902 的紫外次食与天语自透镜观测 | Gaia DR4 双星自透镜",
            subject="2026-12-23 · HST 与天语两年预报、联合拟合和全样本检验",
        )
    )
    doc.save(dest, deflate=True, garbage=4)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prior", type=Path)
    ap.add_argument("--output", type=Path, default=here.parents[2] / "study.pdf")
    ap.add_argument("--second", type=Path, nargs=2)
    ap.add_argument("--appendix", action="store_true")
    args = ap.parse_args()
    doc, titles = build()
    for i, p in enumerate(doc.pages, 1):
        y = max(
            (
                x.position_y + x.height
                for x in p._page_box.descendants()
                if x.element_tag == "main"
            ),
            default=0,
        )
        print(i, round(y))
    part = doc.write_pdf()
    with tempfile.TemporaryDirectory() as tmp:
        if args.prior is None:
            args.prior = Path(tmp) / "prior.pdf"
            subprocess.run(
                [
                    sys.executable,
                    str(here.parent / "report.py"),
                    "--output",
                    str(args.prior),
                ]
                + (["--appendix"] if args.appendix else []),
                check=True,
            )
        render(part, args.prior, args.output, titles)
        if args.second:
            render(part, *args.second, titles)
