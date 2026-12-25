"""Render the three-page research note from the checked reference tables."""
import csv
import math
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
OUT = HERE / "output/pdf/Snowline_recovery_EN.pdf"
W, H = 595, 842
L, R = 44, 551
INK, DARK, GREY, RULE = "#142e40", "#334e5c", "#536b78", "#d2dfe2"
TEAL, ORANGE, PALE = "#006f72", "#b54919", "#e9f4f2"
B, F, T = "Helvetica-Bold", "Helvetica", "Times-Bold"
REV = "ff090391eabf1ef3dbb642987c9c87f07258c407"


def load(name):
    with (HERE / f"results/{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def row(data, **kw):
    value, = [r for r in data if all(r[k] == v for k, v in kw.items())]
    return value


def label(x, y, s, size=10, font=F, color=INK, align="left"):
    c.setFont(font, size)
    c.setFillColor(HexColor(color))
    fn = {"left": c.drawString, "right": c.drawRightString, "centre": c.drawCentredString}
    fn[align](x, H-y, str(s))


def paragraph(y, s, size=11, leading=15, color=DARK, x=L, width=R-L):
    for line in simpleSplit(s, F, size, width):
        label(x, y, line, size, F, color)
        y += leading
    return y


def line(x1, y1, x2, y2, color=RULE, width=.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x1, H-y1, x2, H-y2)


def rect(x, y, w, h, color):
    c.setFillColor(HexColor(color))
    c.rect(x, H-y-h, w, h, stroke=0, fill=1)


def dot(x, y, radius, color):
    c.setFillColor(HexColor(color))
    c.circle(x, H-y, radius, stroke=0, fill=1)


def page(num, tag, title, lead):
    label(L, 38, "GAIA DR4    /    GOLD     +     OPENORBIT", 9, B, TEAL)
    label(R, 38, tag.upper(), 9, B, GREY, "right")
    line(L, 50, R, 50, TEAL, 1.3)
    label(L, 89, title, 27, T)
    paragraph(114, lead, 12, 16)
    line(L, 791, R, 791)
    label(L, 811, "23 DEC 2026    /    ESA, Gaia, DPAC", 8.5, B, GREY)
    base = "https://github.com/phillippro/Gaia-DR4/tree/" + REV
    for x, title, url in [(216, "Snow-line data", base + "/gold/snowline"),
                          (295, "GJCC 0.6", base + "/gjcc-multipeak/v06"),
                          (351, "OpenOrbit", "https://arxiv.org/abs/2612.30798")]:
        label(x, 811, title, 8.5, B, TEAL)
        end = x + c.stringWidth(title, B, 8.5)
        line(x, 813, end, 813, TEAL, .4)
        c.linkURL(url, (x, H-816, end, H-802))
    label(R, 811, f"RECOVERY     /     {num}   OF   3", 8.5, B, TEAL, "right")


def table(y, columns, headers, rows, step=22, bold=None):
    rect(L, y-15, R-L, 21, INK)
    for i, (x, h) in enumerate(zip(columns, headers)):
        label(x, y, h, 9.3, B, "#ffffff", "right" if i else "left")
    for j, data in enumerate(rows):
        y += step
        if j == bold:
            rect(L, y-step+6, R-L, step, PALE)
        for i, (x, value) in enumerate(zip(columns, data)):
            label(x, y, value, 10.4, B if j == bold else F, INK, "right" if i else "left")
        line(L, y+6, R, y+6)


def note(y, title, body):
    rect(L, y, R-L, 74, PALE)
    rect(L, y, 3, 74, TEAL)
    label(L+14, y+18, title, 11, B, TEAL)
    end = paragraph(y+35, body, 10.4, 13.5, INK, L+14, R-L-28)
    if end > y+80:
        raise ValueError("Note overflows")


def catalogue_page():
    hosts = [r for r in load("hosts") if r["flags"] == "0"]
    memberships = load("membership")
    page(1, "Catalogue   /   observed candidates", "Similar counts, different hosts",
         "The linear snow line puts 256 of 461 unflagged hosts in the central band. A fixed period puts 258 there. The bands share 175 hosts. The remaining 164 in their union fall into just one of the two bands.")
    label(L, 175, "Which orbits fall in the central band?", 14, B)
    colors = dict(linear_only=TEAL, period_only=ORANGE, both=INK, neither="#9caeb6")
    for x, k, title in zip([L+4, 183, 323, 438], colors, ["Linear only", "Period only", "Both", "Neither"]):
        dot(x, 194, 3.3, colors[k])
        label(x+9, 197, f"{title}  ({sum(r['membership']==k for r in hosts)})", 9.3, B, colors[k] if k != "neither" else GREY)
    px = lambda m: 91 + 451*(m-.6)/.8
    py = lambda p: 421 - 205*math.log(p/120)/math.log(6700/120)
    for p in [150, 300, 600, 1000, 1500, 2500, 4000, 6000]:
        line(91, py(p), 542, py(p))
        label(82, py(p)+3, f"{p:,}", 8.2, F, GREY, "right")
    for m in [.6, .8, 1, 1.2, 1.4]:
        line(px(m), 216, px(m), 421)
        label(px(m), 435, f"{m:.1f}", 9, F, GREY, "centre")
    c.saveState()
    c.translate(51, H-318)
    c.rotate(90)
    c.setFillColor(HexColor(GREY))
    c.setFont(B, 9)
    c.drawCentredString(0, 0, "Period in days  (log scale)")
    c.restoreState()
    label(316, 450, "Host mass in solar masses", 9, B, GREY, "centre")
    for edge in [-.075, .075]:
        p0 = 365.25 * (2.7 * 10**edge)**1.5
        c.setDash(4, 3)
        line(91, py(p0), 542, py(p0), ORANGE, 1)
        c.setDash()
        prev = None
        for j in range(81):
            m = .6 + .01*j
            xy = (px(m), py(p0 * math.sqrt(m**3/(m + 10/1047.35))))
            if prev:
                line(*prev, *xy, TEAL, 1)
            prev = xy
    for r in sorted(hosts, key=lambda h: h["membership"] != "neither"):
        dot(px(float(r["host_msun"])), py(float(r["days"])), 1.85, colors[r["membership"]])
    paragraph(469, "Solid lines show the linear band for a companion of 10 Jupiter masses. Each point uses its own fitted mass. Dashed lines enclose the fixed-period band (1,251 to 2,100 days).", 9.6, 12.5, GREY)
    rows = []
    for group, title in zip(["low", "mid", "high", "all"], ["0.6 to <0.8", "0.8 to <1.0", "1.0 to 1.4", "All hosts"]):
        r = row(memberships, sample="zero", host_bin=group)
        rows.append([title] + [r[k] for k in ["hosts", "both", "linear_only", "period_only", "neither"]])
    table(516, [52, 207, 274, 368, 462, 541], ["Host mass (solar)", "Hosts", "Both", "Linear only", "Period only", "Neither"], rows, bold=3)
    note(633, "Warnings change the comparison",
         "Among the 664 screened hosts with a warning, 657 fall in the fixed-period band and 303 in the linear band. Before removing them, the counts are 915 and 559. The warning cut alone changes the difference from 356 hosts to two.")
    paragraph(730, "The 22 December update uses hosts within 500 pc and dark companions of 5 to <20 Jupiter masses. The linear proxy is 2.7 au times host mass in solar units. The inner, central and outer bands have edges at -0.225, -0.075, +0.075 and +0.225 dex in log radius relative to the proxy. Each includes its lower edge.", 9.6, 13, GREY)
    c.showPage()


def recovery_page():
    page(2, "Simulation   /   injection and recovery", "The outer band loses reliable periods",
         "OpenOrbit detected 145 of 1,710 outer-band injections against resampled Gaia residuals. Only 38 recovered the input period to within 5%. The decline persists when the same stars contribute to every band.")
    label(L, 175, "OpenOrbit outcomes by true orbital band", 14, B)
    paragraph(194, "Each percentage uses all injections in the band as its denominator. Bars share a 0 to 20% scale.", 10, 13, GREY)
    for x, col, s in [(L, "#a5c5cd", "Detected"), (165, TEAL, "Detected with period error below 5%")]:
        rect(x, 211, 10, 9, col)
        label(x+16, 219, s, 9.8, B, DARK)
    data = load("trials")
    for j, name in enumerate(["inner", "centre", "outer"]):
        r = row(data, sample="all", model="linear", noise="empirical", band=name)
        y = 242 + 53*j
        label(L, y+10, name.title(), 11, B)
        label(L, y+25, f"{int(r['trials']):,} trials", 9.3, F, GREY)
        for k, key, n, color in [(0, "detection_rate", "detected", "#a5c5cd"), (1, "recovery5", "p5", TEAL)]:
            val = float(r[key])
            rect(120, y+k*16, 1560*val, 12, color)
            label(129+1560*val, y+10+k*16, f"{100*val:.1f}%   ({r[n]})", 10, B, DARK if not k else TEAL)
    line(L, 396, R, 396)
    label(L, 422, "What changes when every star has equal weight?", 14, B)
    paragraph(443, "For each of 351 stars with trials in all three bands, average the outcomes within each band. Then average those rates over stars. The same draws received two noise backgrounds.", 10.6, 14)
    pairs = load("paired")
    rows = []
    for bg, title in [("empirical", "Resampled residuals"), ("synthetic", "Synthetic noise")]:
        for stat, desc in [("det", "Detection"), ("p5", "Period within 5%")]:
            def pair(b):
                return row(pairs, sample="all", model="linear", noise=bg, metric=stat, b=b)
            rates = [pair("inner")["rate_b"], pair("inner")["rate_a"], pair("outer")["rate_b"]]
            rows.append([title, desc] + [f"{float(v):.1%}" for v in rates])
    table(491, [52, 314, 398, 472, 541], ["Background", "Outcome", "Inner", "Centre", "Outer"], rows, bold=1)
    paragraph(607, "The centre exceeds the outer band by 11.2 percentage points for period recovery on resampled residuals. Omitting each of 11 contributing regions in turn gives 9.8 to 12.2 points. Restricting host masses to at most 1.1 solar masses keeps the full linear window below 4,000 days and gives a 13.8-point gap on 272 stars.", 10.6, 14)
    note(665, "The highest host-mass bin has little outer coverage",
         "For hosts of 1.0 to 1.4 solar masses, only one of 722 outer injections passed the 5% test on resampled residuals. The catalogue has no unflagged outer host in this mass range. The pilot cannot determine how many such companions exist.")
    paragraph(760, "The GJCC 0.6 pilot supplies 11,974 distinct dark-companion draws on 735 stars in 12 regions after the mass and distance cuts. Repeated draws on one star share its cadence. Omission ranges measure sensitivity to sky coverage.", 9.4, 12, GREY)
    c.showPage()


def scenarios_page():
    page(3, "Simulation   /   population scenarios", "Period recovery can reverse the ranking",
         "With a peak at a fixed period, the fixed band leads by 1.4 percentage points at input. After detection and accurate period recovery, the linear band leads by 5.3 points. A larger central count alone cannot identify a moving peak.")
    label(L, 177, "Linear minus fixed-period central share", 14, B)
    paragraph(196, "Percentage points on the same weighted trials, with band membership fixed at the input orbit.", 10, 13, GREY)
    data = load("forward")
    for x, col, text in [(L+4, ORANGE, "All inputs"), (163, TEAL, "Detected with period error below 5% on resampled residuals")]:
        dot(x, 219, 3.3, col)
        label(x+9, 222, text, 9.6, B, DARK)
    xpos = lambda v: 238 + 17*v
    for tick in [-4, 0, 4, 8, 12, 16]:
        x = xpos(tick)
        label(x, 244, str(tick), 8.7, B, GREY, "centre")
        line(x, 250, x, 394, GREY if tick == 0 else RULE, .9 if tick == 0 else .55)
    titles = ["Smooth", "Fixed radius", "Fixed period", "Linear snow line"]
    rows = []
    for i, (scenario, title) in enumerate(zip(["smooth", "radius", "period", "linear"], titles)):
        y = 268 + 36*i
        label(L, y+3, title, 10.5, B if i == 2 else F)
        def get(stage):
            return row(data, sample="all", scenario=scenario, stage=stage)
        a, b = [100*float(get(stage)["difference"]) for stage in ["input", "empirical_p5"]]
        line(xpos(a), y, xpos(b), y, "#96abb2", 1.6)
        dot(xpos(a), y, 4, ORANGE)
        dot(xpos(b), y, 4, TEAL)
        label(xpos(a)-8, y+3, f"{a:+.1f}", 9.8, B, ORANGE, "right")
        label(xpos(b)+8, y+3, f"{b:+.1f}", 9.8, B, TEAL)
        rows.append([title] + [f"{float(get(stage)['difference'])*100:+.1f}" for stage in
                               ["input", "empirical_det", "empirical_p5", "synthetic_p5"]])
    label(L, 420, "The period requirement changes which band leads", 13.4, B)
    table(449, [52, 222, 325, 438, 541], ["Input model", "Input", "Detected (E)", "Within 5% (E)", "Within 5% (S)"], rows, bold=2)
    paragraph(560, "E uses resampled empirical residuals. S uses synthetic noise. Entries are differences in percentage points. Omitting one region at a time gives +1.5 to +10.3 points for the fixed-period model under the empirical 5% cut. The synthetic range crosses zero (-1.0 to +4.3). These are sensitivity checks.", 10, 13.5)
    label(L, 623, "How the scenarios work", 12.5, B)
    paragraph(642, "The baseline assigns equal expected weight to stars, with a flat density in log period (10 to 4,000 days) and log mass (5 to 20 Jupiter masses). Each peaked case doubles the local density at its centre with a Gaussian width of 0.075 dex in log radius. The fixed scales are 2.7 au and 1,620 days. The 656 empirical recoveries come from 160 stars. All scenarios reuse these outcomes.", 10, 13.5)
    note(702, "What would allow an occurrence measurement?",
         "Use a stellar parent sample with non-detections. Retain fitted periods, masses and warning bits for every trial, then repeat the catalogue cuts and measure migration between bands. The compact trial files lack fitted orbits and catalogue warnings.")
    c.showPage()


if __name__ == "__main__":
    OUT.parent.mkdir(parents=True, exist_ok=True)
    c = Canvas(str(OUT), pagesize=(W, H), invariant=1, pageCompression=1)
    c.setTitle("What the observing window does to a snow-line test")
    c.setAuthor("Gaia-DR4  /  GOLD snow-line project")
    catalogue_page()
    recovery_page()
    scenarios_page()
    c.save()
    print(OUT)
