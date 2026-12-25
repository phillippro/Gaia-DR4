"""Rebuild the five-page December 2026 note after checking the reference tables."""
import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
OUT = HERE/"output/pdf/Snowline_OpenOrbit_Gilbert_EN.pdf"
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
    txt(R, 810, f"ECCENTRICITY    /    {n} OF 5", 8.5, B, TEAL, "right")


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


def errorbar(x, y, d, color):
    a, b, m = [x(float(d[k])) for k in ["lo", "hi", "mean_e"]]
    line(a, y, b, y, color, 1.6)
    for v in (a, b):
        line(v, y-3.3, v, y+3.3, color, 1.2)
    dot(m, y, 3.7, color)


def overview():
    page(1, "Observed orbits   /   0.8 to 23 Jupiter masses", "Fitted eccentricity rises with mass",
         "The trend appears both inside and outside the GOLD list. At 4–10 Jupiter masses, "
         "where Gilbert et al. find the clearest evidence for two components, the mean fitted "
         "eccentricity shows no measurable excess at the nominal snow line.")
    section(181, "Mean fitted eccentricity in the OpenOrbit sample")
    for xx, s, color in [(L, "On the GOLD list", TEAL), (185, "Outside GOLD", WARM)]:
        dot(xx+4, 203, 3.7, color)
        txt(xx+14, 206, s, 10, B, color)
    txt(R, 206, "Points show means with 95% bootstrap intervals", 9.4, F, GREY, "right")
    scale = lambda e: 148+(e-.25)*301/.30
    for tick in range(25, 56, 5):
        x = scale(tick/100)
        line(x, 224, x, 370)
        txt(x, 385, f"{tick/100:.2f}", 9.5, F, GREY, "mid")
    for j, mass in enumerate(["0.8-4", "4-10", "10-23"]):
        y = 246+j*51
        txt(L, y+3.5, mass.replace("-", "–"), 12.5, B)
        for label, shift, color in [("overlap", -9, TEAL), ("outside", 9, WARM)]:
            d = get("means", sample=label, mass=mass)
            errorbar(scale, y+shift, d, color)
            txt(R, y+shift+3.5, f"{show(d['mean_e'])}   (n = {d['n']})", 10.2, B, color, "right")
    txt(L, 385, "Jupiter masses", 9.5, B, GREY)
    line(L, 401, R, 401)
    section(429, "How large is the difference?")
    body(451, "Across all 638 hosts, the three means are 0.343, 0.396 and 0.456. The high bin exceeds the "
         "low bin by 0.113 (95% interval +0.071 to +0.154). Outside GOLD the difference is "
         "+0.128 (+0.073 to +0.180). The 10–13 bin alone averages 0.456.", 502)
    body(516, "Within 4–10, a doubling in inferred mass corresponds to an increase of 0.103 in fitted "
         "eccentricity (robust standard error 0.025) after accounting for log period, host mass "
         "and distance. Shared orbit errors and detection effects can also produce associations.", 566)
    section(597, "Which stars enter the comparison?")
    body(619, "The 22 December candidate extract contains 89,542 OpenOrbit v2.4 fits. "
         "The project quality and mass cuts leave 4,116 candidates around 0.6–1.4 solar-mass hosts "
         "within 500 pc. The contamination screen leaves 1,583, and 638 have zero warning bits. "
         "Of those, 298 match a GOLD source ID and 340 are outside the list.", 669, 11, 14.6)
    note(692, 82, "Scope of the inference",
         "These are fitted orbits with masses inferred for dark companions. The extract lacks the "
         "parent stars needed to estimate occurrence. The intervals resample hosts 10,000 times "
         "and omit orbit uncertainty, selection bias and unresolved stellar companions.")
    c.showPage()


def radial():
    page(2, "Observed orbits   /   Location", "Does eccentricity peak at the snow line?",
         "In the 4–10 bin, the inner, central and outer means are 0.412, 0.396 and 0.381. "
         "The centre lies almost exactly halfway between the flanks. This also holds within "
         "the uncertainty for the stars outside GOLD.")
    section(181, "Centre minus the equally weighted mean of the two flanks")
    rows = []
    for sample, mass, label in [
        ("unflagged", "0.8-4", "0.8–4"), ("unflagged", "4-10", "4–10"),
        ("outside", "4-10", "4–10 outside GOLD"), ("unflagged", "10-23", "10–23"),
        ("screened", "10-23", "10–23 with warnings included"),
        ("no_bit4", "10-23", "10–23 excluding bit 4")]:
        d = get("profiles", sample=sample, mass=mass, scale="linear")
        bounds = f"{show(d['lo'])} to {show(d['hi'])}"
        rows.append([label, d["inner"], d["centre"], d["outer"], show(d["contrast"], 4, True), bounds])
    table(214, [51, 248, 298, 346, 421, 543],
          ["Jupiter masses", "Inner", "Centre", "Outer", "Difference", "95% interval"], rows, bold=1)
    body(381, "Counts include only hosts in the three bands. The first four rows require zero flags. "
         "Resampling preserves the number of hosts in each band. Rows overlap.", 411, 10.2, 13.5, GREY)
    section(439, "A warning changes the apparent high-mass signal")
    body(461, "In the 10–23 bin, removing the long-period warning reduces the contrast from +0.077 "
         "to +0.002. With warnings included, the centre and outer flank both average about 0.60. "
         "That shape looks like a step, even though the contrast is positive.", 507)
    body(522, "El-Badry et al. caution against using the best-fitting periods of flagged partial orbits. "
         "For periods over 1,000 days, bit 4 marks weak or unavailable significance of the sampled "
         "astrometric semimajor axis. The flagged rows serve only to show sensitivity to that cut.", 574)
    section(602, "The fixed-period control overlaps the snow-line band")
    body(624, "Of 368 hosts at 4–10, 222 are central for the linear snow line and 219 for a fixed "
         "4.44-year period. Only 151 are central for both. Including both indicators and the same "
         "log controls gives a linear-band coefficient of +0.022 (95% range −0.016 to +0.061). "
         "Just five stars reach the outer fixed-period band.", 676, 11.1, 14.6)
    note(694, 80, "How to read the bands",
         "At one solar mass the proxy is 2.7 au. It scales linearly with stellar mass. "
         "Band edges in log10(a / proxy) are −0.225, −0.075, +0.075 and +0.225. "
         "The fixed-period control uses the same edges and accounts for total system mass.")
    c.showPage()


def predictive():
    page(3, "Prediction   /   4 to 10 Jupiter masses", "Can two components predict new hosts?",
         "We fit two distributions to the OpenOrbit eccentricities of 190 GOLD hosts and scored "
         "them on 178 other OpenOrbit stars. The mixture fit the first group better. Its advantage "
         "did not carry over to the second group.")
    section(179, "Predicted densities and the observed test sample")
    x = lambda val: 73 + 471*val
    y = lambda val: 365 - 47*val
    for i in range(4):
        line(x(0), y(i), x(1), y(i))
        txt(61, y(i)+3, str(i), 9.5, F, GREY, "right")
    for d in load("test_histogram"):
        a, b, v = (float(d[k]) for k in ("lower", "upper", "density"))
        rect(x(a)+.65, y(v), x(b)-x(a)-1.3, y(0)-y(v), LIGHT)
    curves = load("curves")
    for family, color in [("beta", TEAL), ("rayleigh_gaussian", WARM)]:
        points = [(x(float(d["e"])), y(float(d[family]))) for d in curves]
        c.setLineJoin(1)
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(2.1)
        path = c.beginPath()
        path.moveTo(points[0][0], H-points[0][1])
        for xx, yy in points[1:]:
            path.lineTo(xx, H-yy)
        c.drawPath(path)
    for i in range(6):
        txt(x(i/5), 381, f"{i/5:.1f}", 9.5, F, GREY, "mid")
    txt(73, 204, "Density", 9.6, B, GREY)
    rect(209, 196, 14, 8, LIGHT)
    txt(229, 204, "Outside GOLD", 9.4, B, DARK)
    for pos, color, ll in [(317, TEAL, "Beta"), (383, WARM, "Rayleigh + Gaussian")]:
        line(pos, 200, pos+16, 200, color, 2)
        txt(pos+22, 204, ll, 9.4, B, color)
    txt(308, 399, "Fitted eccentricity", 10, B, GREY, "mid")
    body(425, "The two components peak at 0.212 and 0.487. Their weighted sum has one "
         "maximum near 0.455. The beta curve peaks at 0.343. Both densities integrate to one. "
         "The histogram uses a bin width of 0.05.", 466, 10.6, 14)
    section(489, "Difference in total predictive log score")
    rows = []
    for key, desc in [("4-10", "All test stars"), ("4-10_common", "GOLD-like limits"),
                      ("4-10_mass", "Mass-dependent fits"), ("4-10_q", "Mass-ratio-dependent fits")]:
        d = get("predictive_scores", comparison=key)
        rows.append([desc, d["test"], show(d["beta"], 2), show(d["mixture"], 2),
                     show(d["mix_minus_beta"], 2, True), show(d["fixed_fit_se"], 2)])
    table(520, [51, 254, 317, 382, 478, 543],
          ["4–10 Jupiter masses", "Test n", "Beta", "Mixture", "Mix minus beta", "SE"], rows, 0, 21)
    body(634, "Positive differences favour the mixture. SE holds the fitted models fixed. Refitting and "
         "rescoring after resampling both groups 2,000 times gives a central 95% range of −13.86 "
         "to +4.77 nats on all test stars. The second row limits both samples to 200 pc, 0.6–1.0 "
         "solar masses and 300–3,000 days.", 681, 10.5, 13.7)
    note(694, 80, "How this compares with Gilbert et al.",
         "Table 6 reports a WAIC difference of 12.6 ± 7.1 favouring their mixture at 4–10. "
         "They model orbital posteriors and selection. Our scores use selected point estimates "
         "and a different metric. This test cannot establish or exclude two intrinsic populations.")
    c.showPage()


def stability():
    page(4, "Orbit checks   /   Gaia source IDs", "How stable are individual assignments?",
         "OpenOrbit and Gaia NSS share observations. With periods within 5% and inferred masses "
         "within 30%, fitted eccentricities differ by over 0.1 for 87 of 426 candidates. "
         "Counting point estimates in a window can change which stars make the list.")
    section(180, "The same 244 hosts at 4–10 Jupiter masses")
    body(202, "Hold OpenOrbit mass bins fixed. The low window spans 0.075–0.325 and the high window "
         "spans 0.405–0.655. Each row shows how NSS places the same stars.", 238)
    rows = []
    for label in ("low", "high", "other"):
        counts = [get("nss_windows", sample="unflagged", mass="4-10",
                      oo_window=label, nss_window=k)["n"] for k in ("low", "high", "other")]
        rows.append(["OpenOrbit " + label, *counts, str(sum(int(i) for i in counts))])
    table(264, [51, 263, 352, 446, 543], ["Fitted window", "NSS low", "NSS high", "NSS other", "Total"], rows)
    body(365, "Of the 67 hosts that change window, 11 switch directly between low and high. Yet the "
         "snow-line contrasts are similar on the paired stars, +0.007 with OpenOrbit eccentricities "
         "and +0.009 with NSS. The two fits use the same radial bands here.", 409)
    section(435, "Cross-check against the examples in Gilbert et al., Table 8")
    body(457, "All ten published example IDs match the GOLD working list. Three have OpenOrbit fits "
         "in the extract. The remaining seven have no fit in this extract. These examples cannot "
         "measure the match rate of the complete release.", 496, 10.9, 14.5)
    rows = []
    for d in load("table8_audit"):
        if d["oo_in_extract"] != "True":
            continue
        rows.append([d["source_id"], show(d["paper_mode_e"]), show(d["oo_e"]),
                     show(d["gold_days"], 1), show(d["oo_days"], 1)])
    table(526, [51, 268, 345, 448, 543],
          ["Gaia DR4 source ID", "Paper e mode", "OO e", "GOLD days", "OO days"], rows)
    body(625, "The paper assigns classes only when at least half the joint posterior samples enter a "
         "mass and eccentricity region. A mode can fall outside that region. For example, source "
         "193705911271296384 is class S with an eccentricity mode of 0.381.", 676, 11, 14.9)
    note(690, 84, "A targeted test of mass versus mass ratio",
         "The reported transition near 3.7 Jupiter masses or q = 0.0044 puts 31 hosts on opposite "
         "sides of the two thresholds. For 15, an agreeing NSS solution preserves both positions. "
         "The transitions table lists them first for joint orbit and host-mass checks.")
    c.showPage()


def simulation():
    page(5, "Simulation   /   GJCC 0.6", "Recovery favours less eccentric orbits",
         "On 310 matched pilot stars, the pipeline detected and recovered the period within 5% "
         "for 5.01% of low-eccentricity injections and 2.04% of high-eccentricity injections. "
         "These are averages over stars, using empirical residuals.")
    section(179, "What happened to the individual injections?")
    rows = []
    for key, desc in [("low", "Low  (0.075–0.325)"), ("high", "High  (0.405–0.655)"), ("other", "Other")]:
        d = get("injections", domain="period", mass="4-10", noise="empirical", window=key)
        rows.append([desc, f"{int(d['draws']):,}", d["det"], d["p5"], f"{100*float(d['recovery5']):.2f}%"])
    table(210, [51, 253, 333, 448, 543],
          ["Injected eccentricity", "Draws", "Detected", "Period within 5%", "Per draw"], rows)
    body(310, "These 3,776 draws cover 4–10 Jupiter masses and 300–3,000 days on 678 stars. "
         "The last two columns require detection. The table weights each draw equally. The "
         "headline instead averages within each star sampled in both windows.", 353, 10.8, 14.5)
    section(383, "The recovery gap persists across noise models")
    rows = []
    for noise, name in [("empirical", "Resampled residuals"), ("synthetic", "Synthetic noise")]:
        d = get("matched_stars", domain="period", mass="4-10", noise=noise, metric="p5")
        vals = [f"{100*float(d[k]):.2f}" for k in ("low", "high", "low_minus_high", "lo", "hi")]
        rows.append([name, vals[0]+"%", vals[1]+"%", vals[2], vals[3]+" to "+vals[4]])
    table(414, [51, 258, 330, 433, 543],
          ["Matched hosts", "Low", "High", "Gap in points", "95% interval"], rows)
    body(490, "Intervals resample matched stars. Omitting each of 11 contributing sky regions gives "
         "an empirical gap of 1.64 to 3.89 percentage points. Both noise models share orbits. "
         "Individual draws can have different masses, periods and orientations within each window.", 537, 10.9, 14.7)
    section(565, "A smooth input distribution changes after selection")
    body(587, "We weighted the injections to a Beta(2,3) eccentricity distribution below 0.9 and "
         "a population flat in log mass and period. At 4–10 Jupiter masses, mean true eccentricity "
         "falls from 0.396 to 0.329 after detection, then to 0.321 after period recovery on "
         "empirical residuals. Only 48 stars supply the 152 successful draws.", 640, 11, 14.6)
    body(663, "The stored trials lack fitted eccentricities, masses, periods and warning bits. "
         "The pilot stars also have a different distance distribution. These rates cannot "
         "correct the catalogue counts or the fitted eccentricity distribution.", 706, 10.8, 14.1)
    note(718, 56, "Next measurement",
         "Retain non-detections and fitted orbits. Test recovery of a known peak on withheld stars.")
    c.showPage()


def main():
    global c
    OUT.parent.mkdir(parents=True, exist_ok=True)
    c = Canvas(str(OUT), pagesize=(W, H), invariant=1, pageCompression=1)
    c.setTitle("Gaia DR4 | Companion mass, eccentricity and the snow line")
    c.setAuthor("Gaia DR4 Snowline analysis")
    c.setSubject("OpenOrbit v2.4, the GOLD sample, and GJCC injection tests")
    for fn in (overview, radial, predictive, stability, simulation):
        fn()
    c.save()
    print(OUT)


if __name__ == "__main__":
    main()
