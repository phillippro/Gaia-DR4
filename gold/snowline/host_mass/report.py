"""Rebuild the three-page host mass study after checking the reference tables."""
import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
OUT = HERE/"output/pdf/Snowline_host_mass_EN.pdf"
W, H = 595, 842
L, R = 43, 552
INK, DARK, GREY = "#102e43", "#294754", "#4d6775"
TEAL, PALE, LIGHT = "#006e68", "#e6f3f0", "#d2e4e5"
WARM, RULE = "#b4491c", "#cbdade"
F, B, T = "Helvetica", "Helvetica-Bold", "Times-Bold"
ANCHOR = "https://github.com/phillippro/Gaia-DR4/tree/"
LINKS = [
    (187, "Snowline", ANCHOR+"d0644a15ac53fe3fa3169e4d3f6be08ab66d9dde/gold/snowline"),
    (243, "GJCC", ANCHOR+"ff090391eabf1ef3dbb642987c9c87f07258c407/gjcc-multipeak/v06"),
    (281, "El-Badry et al.", "https://arxiv.org/pdf/2612.30798"),
    (356, "Gilbert et al.", "https://arxiv.org/pdf/2612.37650")]


def load(name):
    with (HERE/f"results/{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def get(name, **conditions):
    row, = [r for r in load(name) if all(r[k] == v for k, v in conditions.items())]
    return row


def txt(x, y, s, size=10, font=F, ink=INK, align="left"):
    s = str(s)
    c.setFont(font, size)
    c.setFillColor(HexColor(ink))
    width = c.stringWidth(s, font, size)
    start = x - {"left": 0, "right": width, "mid": width/2}[align]
    if start < 28 or start+width > 569:
        raise ValueError(f"Width at {y} for {s}")
    c.drawString(start, H-y, s)


def body(y, s, end, size=11.3, leading=15.3, ink=DARK, x=L, width=R-L):
    lines = simpleSplit(s, F, size, width)
    last = y + (len(lines)-1)*leading
    if last > end:
        raise ValueError(f"Last baseline {last:.1f} > {end}. Edit {s[:42]}")
    for i, line_text in enumerate(lines):
        txt(x, y+i*leading, line_text, size, F, ink)


def line(x, y, x2, y2, ink=RULE, thick=.7):
    c.setStrokeColor(HexColor(ink))
    c.setLineWidth(thick)
    c.line(x, H-y, x2, H-y2)


def rect(x, y, w, h, color):
    c.setFillColor(HexColor(color))
    c.rect(x, H-y-h, w, h, stroke=0, fill=1)


def dot(x, y, r, color):
    c.setFillColor(HexColor(color))
    c.circle(x, H-y, r, stroke=0, fill=1)


def page(n, tag, title, lead):
    c.bookmarkPage("page" + str(n))
    c.addOutlineEntry(title, "page" + str(n))
    txt(L, 38, "GAIA DR4     /     GOLD  +  OPENORBIT", 9, B, TEAL)
    txt(R, 38, tag.upper(), 9, B, GREY, "right")
    line(L, 50, R, 50, TEAL, 1.35)
    txt(L, 87, title, 26.7, T)
    body(112, lead, 145, 12, 16)
    line(L, 790, R, 790)
    txt(L, 810, "23 DEC 2026   /   ESA, Gaia, DPAC", 8.0, B, GREY)
    for x, label, url in LINKS:
        txt(x, 810, label, 8.5, B, TEAL)
        end = x+c.stringWidth(label, B, 8.5)
        line(x, 812, end, 812, TEAL, .4)
        c.linkURL(url, (x, H-816, end, H-801))
    txt(R, 810, f"HOST MASS    /    {n} OF 3", 8.5, B, TEAL, "right")


def section(y, s):
    txt(L, y, s, 14, B)


def note(y, height, title, desc):
    rect(L, y, R-L, height, PALE)
    rect(L, y, 3, height, TEAL)
    txt(L+14, y+20, title, 11.3, B, TEAL)
    body(y+38, desc, y+height-9, 10.8, 14.2, DARK, L+14, R-L-26)


def table(y, positions, head, rows, bold=None, step=23, size=10.4):
    rect(L, y-15, R-L, 22, INK)
    for j, row in enumerate([head, *rows]):
        if j == 0:
            color, font, s = "#ffffff", B, 9.4
        else:
            color, font, s = INK, B if j-1 == bold else F, size
            if j-1 == bold:
                rect(L, y-step+7, R-L, step, PALE)
            line(L, y+7, R, y+7)
        previous = 0
        for i, (x, label) in enumerate(zip(positions, row)):
            width = c.stringWidth(label, font, s)
            start = x-width if i else x
            if previous+6 > start:
                raise ValueError(f"Tight table cell {label} at {y} gap={start-previous:.1f}")
            txt(x, y, label, s, font, color, "right" if i else "left")
            previous = x if i else x+width
        y += step


def show(v, n=3, sign=False):
    value = float(v)
    if abs(value) < .5*10**(-n):
        return f"{0:.{n}f}"
    return (f"{value:+.{n}f}" if sign else f"{value:.{n}f}").replace("-", "−")



BASE = "oo_5_20"
GROUPS = [("low", "0.6 to <0.8", "#1255a1"), ("mid", "0.8 to <1.0", TEAL),
          ("high", "1.0 to 1.4", WARM)]


def q(name, sample=BASE, **kw):
    return get(name, sample=sample, **kw)


def mode(field, g):
    return q("modes", quantity=field, width_dex="0.075", group=g)


def integer(num):
    return f"{float(num):,.0f}"


def curves():
    import math
    data = load("mode_curves")
    for i, (g, label, color) in enumerate(GROUPS):
        x = L+171*i
        line(x, 201, x+18, 201, color, 2.2)
        txt(x+24, 204, label+" solar masses", 9.6, B, color)
    for x, quantity, title, ticks, ht in [
            (66, "period_days", "Orbital period in days", [300, 600, 1200, 2400, 4800], 2.5),
            (332, "a_over_snow", "Semimajor axis / snow-line radius", [.4, .6, 1, 1.5, 2.5], 4)]:
        points = [d for d in data if d["quantity"] == quantity]
        start = float(points[0]["log10_value"])
        end = float(points[-1]["log10_value"])
        xpos = lambda v: x+(v-start)*211/(end-start)
        ypos = lambda v: 365-133*v/ht
        txt(x, 224, "Density per dex", 9, B, GREY)
        for v in [0, 1, 2] if ht < 3 else [0, 1, 2, 3, 4]:
            line(x, ypos(v), x+211, ypos(v))
            txt(x-7, ypos(v)+3, v, 8.6, F, GREY, "right")
        if quantity == "a_over_snow":
            c.setDash(3, 3)
            line(xpos(0), 231, xpos(0), 365, GREY, .8)
            c.setDash()
        for g, label, color in GROUPS:
            pairs = [(xpos(float(d["log10_value"])), ypos(float(d["density_per_dex"])))
                     for d in points if d["group"] == g]
            c.setStrokeColor(HexColor(color))
            c.setLineWidth(1.8)
            path = c.beginPath()
            path.moveTo(pairs[0][0], H-pairs[0][1])
            for px, py in pairs[1:]:
                path.lineTo(px, H-py)
            c.drawPath(path)
            peak = min(pairs, key=lambda pair: pair[1])
            dot(*peak, 2.75, color)
        for v in ticks:
            px = xpos(math.log10(v))
            line(px, 365, px, 369)
            txt(px, 381, str(v), 9, F, GREY, "mid")
        txt(x+105.5, 398, title, 10.2, B, DARK, "mid")


def overview():
    page(1, "Detections   /   5 to 20 Jupiter masses", "The detected peak stays near 1,400 days",
         "The apparent pile-up does not consistently follow the snow line as stellar mass changes. "
         "Among 461 unflagged OpenOrbit hosts, the period distributions peak in nearly the same "
         "place. Gaia’s detection limits leave the intrinsic distribution uncertain.")
    section(177, "The same orbits on two scales")
    curves()
    body(422, "Each curve represents one stellar-mass group, normalized to unit area in log space. "
         "Dots mark the density peaks. The dashed line marks the nominal snow line, at 2.7 au "
         "for a solar-mass star and proportional to stellar mass.", 462, 10.4, 14, GREY)
    rows = []
    for g, label, color in GROUPS:
        r = q("host_bins", group=g)
        a, b, u = [mode(k, g) for k in ["period_days", "snow_days", "a_over_snow"]]
        rows.append([label, r["n"], integer(a["mode"]),
                     integer(a["lo"])+"–"+integer(a["hi"]), integer(b["mode"]), show(u["mode"], 2)])
    table(491, [50, 174, 265, 360, 468, 544],
          ["Solar masses", "Stars", "Peak days", "95% range", "Proxy days", "Peak a / s"], rows)
    body(590, "Proxy days are the peaks obtained by putting each companion at its host’s nominal "
         "snow line. The last column gives the peak after dividing each orbital semimajor axis a "
         "by that star’s proxy radius s. The low-mass group peaks outside the line and the "
         "high-mass group peaks inside.", 642, 10.9, 14.8)
    z = q("mode_ratios", width_dex="0.075", quantity="period_days")
    p = q("mode_ratios", width_dex="0.075", quantity="snow_days")
    body(662, f"The ratio of high- to low-mass period peaks is {show(z['high_over_low'], 2)} "
         f"(95% range {show(z['lo'], 2)}–{show(z['hi'], 2)}). The proxy gives {show(p['high_over_low'], 2)}. "
         "At smoothing widths of 0.04 and 0.10 dex in radius, the observed ratio stays "
         "between 1.02 and 1.04.", 705, 10.8, 14.3)
    note(720, 54, "How to read the intervals",
         "We resampled hosts 2,000 times at a width of 0.075 dex. Selection errors are excluded.")
    c.showPage()


def mass_plot():
    data = [r for r in load("fine_bins") if r["in_domain"] == "True"]
    x = lambda m: 92+(m-.6)*552
    y = lambda p: 360-(p-750)*.101
    dot(48, 196, 3.5, TEAL)
    txt(59, 199, "Median observed period with 95% range", 9.5, B, TEAL)
    line(296, 196, 314, 196, WARM, 1.9)
    txt(321, 199, "Median predicted snow-line period", 9.5, B, WARM)
    for v in [800, 1200, 1600, 2000]:
        line(x(.6), y(v), x(1.4), y(v))
        txt(x(.6)-8, y(v)+3, f"{v:,}", 9.5, F, GREY, "right")
    txt(L, 224, "Days", 9.6, B, GREY)
    last = None
    for d in data:
        px = x(float(d["median_host"]))
        lo, hi, med, pred = (y(float(d[k])) for k in ["days_lo", "days_hi", "median_days", "snow_days"])
        if last:
            line(last[0], last[1], px, pred, WARM, 1.75)
        dot(px, pred, 2.3, WARM)
        last = px, pred
        line(px, lo, px, hi, TEAL, 1.55)
        for vy in (hi, lo):
            line(px-3.4, vy, px+3.4, vy, TEAL, 1.35)
        dot(px, med, 3.8, TEAL)
    for j in range(6, 15):
        txt(x(j/10), 377, f"{j/10:.1f}", 9.4, F, GREY, "mid")
    txt(311, 395, "Host mass in solar masses", 10.3, B, DARK, "mid")


def forecast():
    page(2, "Robustness   /   Changing host mass", "A fixed period gives smaller errors",
         "For each stellar-mass range we used the other two ranges to fit the normalization of "
         "each model. A single typical period gave the smallest average error when predicting "
         "the periods of the withheld stars.")
    section(174, "Medians in narrower stellar-mass bins")
    mass_plot()
    body(418, "Bins span 0.1 solar masses and contain 11 to 128 stars. Each point sits at the median "
         "host mass. Intervals resample hosts within each bin 10,000 times.", 446, 10.3, 13.5, GREY)
    rows = []
    for g, label in [(k, lab) for k, lab, _ in GROUPS]+[("all", "All hosts")]:
        values = [q("forecast", held_out=g, model=mod)["mae_log10_period"] for mod in
                  ("period", "radius", "linear", "quadratic")]
        rows.append([label, *[show(v) for v in values]])
    table(474, [51, 234, 330, 433, 543],
          ["Held-out solar masses", "Fixed period", "Fixed radius", "Linear", "Quadratic"], rows, 3, 21)
    body(588, "Entries are mean absolute errors in log10 period. Smaller is better. Relative to a fixed "
         "period, the linear model adds 0.033 dex of error (95% range 0.019–0.050). The difference "
         "is largest in the high-mass group. The middle group alone cannot separate the models.", 635, 11, 14.6)
    body(648, "The fixed-period model also leads for the 638 hosts at 0.8–23 Jupiter masses, the "
         "257 original hosts outside GOLD and all 447 GOLD hosts at 5–20. A 156-host GOLD subset "
         "slightly favours the linear model, with only eight high-mass hosts. Its error difference "
         "of −0.009 dex has a 95% range of −0.033 to +0.017.", 699, 10.7, 14)
    note(709, 65, "A check on the stellar masses",
         "For 204 shared stars we substituted the GOLD host masses at fixed period and companion "
         "mass. This moved 22 stars across the central-band boundary. The count rose by only two.")
    c.showPage()


def selection():
    page(3, "Controls   /   Catalogue and pilot", "Selection can hide a moving peak",
         "Shuffling detected periods across stars reproduces the central counts within the "
         "sampling uncertainty. Injections show why a real moving peak could be harder to see "
         "around more massive stars.")
    section(174, "How many hosts fall near the nominal snow line?")
    rows = []
    for g, label, color in GROUPS:
        r = q("host_bins", group=g)
        u = q("period_shuffle", shuffle="mass_distance", half_dex="0.075", group=g)
        rows.append([label, r["inner"], r["centre"], r["outer"], f"{100*float(r['centre_fraction']):.1f}%",
                     show(u["expected"], 1), u["lo"]+"–"+u["hi"]])
    table(208, [51, 193, 253, 311, 391, 468, 544],
          ["Solar masses", "Inner", "Centre", "Outer", "Centre %", "Expected", "95% range"], rows)
    body(307, "The centre spans 0.84 to 1.19 times the snow-line radius. Equal-width flanks lie either "
         "side in log radius. The 39 hosts beyond both flanks count in the totals. Expected counts "
         "come from reassigning periods among similar companion masses and distances. Ranges cover "
         "95% of 10,000 shuffles.", 358, 10.8, 14.4)
    body(386, "The centre contains 256 hosts versus 248 expected. Outside GOLD the figures are 145 "
         "and 146. These shuffles test the pairing of hosts with detected periods. They do not "
         "measure how completely the survey sampled the underlying population.", 427, 10.8, 14.4)
    section(455, "Period recovery falls on the outer side")
    rows = []
    for g, label, color in GROUPS:
        a = get("pilot_rates", sample=g, noise="empirical")
        b = get("outer_coverage", group=g, support="all", noise="empirical")
        rows.append([label, a["hosts"], f"{100*float(a['rate_a']):.2f}%", f"{100*float(a['rate_b']):.2f}%",
                     b["p5"]+" / "+b["draws"]])
    table(487, [51, 233, 335, 421, 543],
          ["Solar masses", "Matched stars", "Centre rate", "Outer rate", "All outer draws"], rows)
    body(585, "Rates average over stars with injections in all three bands. The last column shows "
         "recoveries per outer injection across all stars. Recovery requires detection and a "
         "period within 5% of the truth. Even with full coverage below the 4,000-day injection "
         "ceiling, only 1 of 354 outer draws succeeds in the high-mass bin.", 636, 10.8, 14.4)
    body(657, "In a simulated population centred on the linear snow line, the three median true periods "
         "are 1,179, 1,438 and 1,824 days. Among the recovered systems they become 1,128, 1,280 "
         "and 1,424 days. The pilot uses resampled Gaia residuals and different host stars.", 706, 10.8, 14.3)
    note(711, 63, "What would establish a physical pile-up?",
         "Include non-detections and inject orbits on the actual stars. Keep fitted periods and "
         "warning bits to test whether the analysis recovers a known shift with stellar mass.")
    c.showPage()


def main():
    global c
    OUT.parent.mkdir(parents=True, exist_ok=True)
    c = Canvas(str(OUT), pagesize=(W, H), invariant=1, pageCompression=1)
    c.setTitle("Does the Gaia DR4 snow-line pile-up move with stellar mass?")
    c.setAuthor("Gaia DR4 Snowline analysis")
    c.setSubject("OpenOrbit v2.4, GOLD and an injection test of mass-dependent selection")
    for fn in (overview, forecast, selection):
        fn()
    c.save()
    print(OUT)


if __name__ == "__main__":
    main()
