"""Render the study report solely from the aggregate CSV files."""

import argparse
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Circle, Ellipse
from matplotlib.textpath import TextToPath
import numpy as np

from verify import tables, select, ROOT


W, H = 595.28, 841.89
L, R = 42, W - 42
B = R - L
INK = "#102E41"
TEXT = "#203D4C"
DIM = "#4D6471"
LINE = "#CDD9DC"
FILL = "#F2F6F6"
SEA = "#006F69"
TINT = "#E6F3F0"
BLUE = "#305C91"
RUST = "#AD5028"
SAND = "#FBF0E8"
WHITE = "#FFFFFF"
SANS, SERIF = "DejaVu Sans", "DejaVu Serif"
TTP = TextToPath()
PDF = "Gaia_RV_acceleration.pdf"
mpl.rcParams.update({"pdf.fonttype": 42, "pdf.compression": 9,
                     "font.family": SANS, "text.usetex": False})


def comma(x):
    return f"{int(x):,}"


def pct(a, n, decimals=1):
    if not n:
        return "—"
    if 0 < a < n and round(100*a/n, decimals) in (0, 100):
        decimals += 1
    return f"{100*a/n:.{decimals}f}%"


def signed(x, digits=2):
    return f"{x:+.{digits}f}".replace("-", "−")


def pp(delta, digits=2):
    return signed(100*delta, digits)


def limits(row, digits=2):
    return f"{pp(row.lo, digits)} to {pp(row.hi, digits)}"


def pair(r):
    return f"{comma(r.before)} → {comma(r.after)}"


def frac(a, b):
    return f"{comma(a)} / {comma(b)}"


@lru_cache(maxsize=4096)
def measure(s, size, bold, font):
    prop = FontProperties(family=font, weight="bold" if bold else "normal", size=size)
    return TTP.get_text_width_height_descent(s, prop, ismath=False)[0]


class Page:
    """A4 canvas. Coordinates are points measured from the top left."""

    def __init__(self, page, section, footer):
        self.f = Figure(figsize=(W/72, H/72), dpi=72, facecolor=WHITE)
        self.trans = self.f.transFigure
        self.num = page
        self.footer = footer
        self.line(L, 49, R, 49)
        self.line(L, 793, R, 793)
        for tilt in (-25, 27):
            self.f.add_artist(Ellipse(((L+8)/W, 1-31/H), 20/W, 8/H, angle=tilt,
                                      transform=self.trans, facecolor="none", edgecolor=SEA, lw=0.95))
        self.dot(L+8, 31, 1.55, RUST)
        self.txt(L+27, 26, "GAIA   /   RV + ASTROMETRY", 8.7, SEA, True)
        self.txt(R, 26, section.upper(), 8.7, DIM, True, align="right")
        self.txt(L, 805, footer, 8.0, DIM)
        self.txt(R, 805, f"{page:02d}    /    09", 8.2, INK, True, align="right")

    def txt(self, x, y, s, size=10.5, color=TEXT, bold=False, align="left", font=SANS,
            width=None, minsize=None):
        s = str(s)
        if width is not None:
            floor = minsize if minsize is not None else size
            if measure(s, size, bold, font) > width:
                size = max(floor, size * width / measure(s, size, bold, font) - .03)
            if measure(s, size, bold, font) > width + .55:
                raise ValueError((self.num, y, "text width", width, measure(s, size, bold, font), s))
        self.f.text(x/W, 1-y/H, s, ha=align, va="top", fontsize=size, fontfamily=font,
                    fontweight="bold" if bold else "normal", color=color, zorder=6)

    def block(self, x, y, s, w=B, size=10.25, color=TEXT, leading=None, bottom=783,
              bold=False, font=SANS):
        words = s.split()
        rows = []
        line = ""
        for word in words:
            trial = line+" "+word if line else word
            if line and measure(trial, size, bold, font) > w-.6:
                rows.append(line)
                line = word
            else:
                line = trial
        if line:
            rows.append(line)
        step = leading or size * 1.44
        for row in rows:
            self.txt(x, y, row, size, color, bold, font=font, width=w+.5)
            y += step
        if y - step + size > bottom+.01:
            raise ValueError((self.num, "text bottom", round(y-step+size, 1), bottom, s))
        return y

    def line(self, x, y, x2, y2, color=LINE, lw=.75, z=2, style="-"):
        self.f.add_artist(Line2D([x/W, x2/W], [1-y/H, 1-y2/H], color=color,
                                 lw=lw, solid_capstyle="round", zorder=z,
                                 linestyle=style, transform=self.trans))

    def box(self, x, y, w, h, color=FILL, z=0):
        self.f.add_artist(Rectangle((x/W, 1-(y+h)/H), w/W, h/H,
                                    transform=self.trans, linewidth=0, facecolor=color, zorder=z))

    def dot(self, x, y, r, color, border=None, z=4):
        self.f.add_artist(Ellipse((x/W, 1-y/H), 2*r/W, 2*r/H, facecolor=color,
                                  edgecolor=border or color, lw=.8, zorder=z, transform=self.trans))

    def heading(self, title, subtitle):
        self.txt(L, 70, title, 23.4, INK, True, font=SERIF, width=B, minsize=19.2)
        self.block(L, 112, subtitle, size=11.4, color=DIM, leading=16.4, bottom=159)

    def sub(self, y, name, right=None):
        w = B
        if right:
            self.txt(R, y+2, right, 8.35, DIM, align="right")
            w -= measure(right, 8.35, False, SANS) + 10
        self.txt(L, y, name, 12.0, INK, True, width=w, minsize=10.7)

    def note(self, y, h, title, body, warm=False, size=10.05):
        color = RUST if warm else SEA
        self.box(L, y, B, h, SAND if warm else TINT)
        self.box(L, y, 2.6, h, color)
        self.txt(L+14, y+11, title, 10.7, color, True, width=B-25)
        self.block(L+14, y+30, body, B-27, size=size, leading=size*1.39,
                   bottom=y+h-7)

    def table(self, y, names, widths, rows, height=24, size=9.6, accent=(), left=(0,)):
        widths = B * np.array(widths, float) / sum(widths)
        self.box(L, y, B, 22, INK)
        for j, row in enumerate([names]+rows):
            header = j == 0
            pos = y if header else y + 22 + (j-1)*height
            if not header:
                if j-1 in accent:
                    self.box(L, pos, B, height, TINT)
                elif j % 2 == 0:
                    self.box(L, pos, B, height, FILL)
            start = L
            for k, (value, w) in enumerate(zip(row, widths)):
                side = "left" if k in left else "right"
                x = start+6 if k in left else start+w-6
                sty = header or (j-1 in accent)
                col = WHITE if header else (SEA if j-1 in accent else TEXT)
                fs = 8.25 if header else size
                self.txt(x, pos+((22 if header else height)-fs)/2-.3, value, fs, col, sty, side,
                         width=w-11, minsize=7.5 if header else size-.9)
                start += w
        end = y+22+height*len(rows)
        self.line(L, end, R, end)
        return end

    def save(self, pdf):
        pdf.savefig(self.f)
        self.f.clear()


def contrasts(d, degree=9, cohort="extension", window="later", threshold="primary",
              first=None, second="tied"):
    return select(d["rv"], degree=degree, cohort=cohort, window=window,
                  threshold=threshold, first=first or ("rv" if degree == 7 else "masked"),
                  second=second)


def forest(p, y, groups, lo, hi, ticks, gap=31, layout=157, right=114):
    """Compact paired changes in percentage points with numerical intervals."""
    x0, x1 = L+layout, R-right
    def ux(x):
        return x0+(x-lo)/(hi-lo)*(x1-x0)
    end = y+(len(groups)-1)*gap
    for value in ticks:
        x = ux(value)
        p.line(x, y-12, x, end+12, DIM if value == 0 else LINE, 1 if value == 0 else .56)
        p.txt(x, end+18, str(value).replace("-", "−"), 8.3, DIM, align="center")
    for j, (label, row, color) in enumerate(groups):
        v = y+j*gap
        left, mid, last = [ux(100*val) for val in (row.lo, row.gain, row.hi)]
        assert x0-.2 <= left <= mid <= last <= x1+.2, (label, row)
        p.txt(L, v-4.6, label, 9.6, TEXT, width=layout-8, minsize=8.5)
        p.line(left, v, last, v, color, 1.85, 3)
        for x in [left, last]:
            p.line(x, v-3.2, x, v+3.2, color, 1., 3)
        p.dot(mid, v, 3.65, color, WHITE)
        p.txt(R, v-4.55, f"{pp(row.gain)}   [{pp(row.lo)}, {pp(row.hi)}]",
              9.05, color, True, "right", width=right-5, minsize=8.1)


def opening(pdf, d):
    p = Page(1, "Research report   /   1 January 2027", "Gaia RV and astrometric acceleration     •     Results from the extension sample")
    a, b = [contrasts(d, k) for k in (7, 9)]
    s = select(d["seven"], cohort="extension")
    n = select(d["nine"], cohort="extension", rule="joint128")
    p.txt(L, 77, "Can Gaia accelerations", 29, INK, True, font=SERIF)
    p.txt(L, 116, "pin down an orbit?", 29, INK, True, font=SERIF)
    rival = competition(d, "period")
    p.block(L, 176, "In the nine-parameter sample, acceleration derivatives improve radial "
            f"velocity (RV) forecasts and constrain the pole. Even so, {comma(rival.after)} "
            f"of {comma(rival.n)} stars admit a period at least a factor 1.10 away.",
            size=12.5, leading=18.6, color=TEXT, bottom=240)
    p.sub(266, "Change in later RV pass rate", "Percentage points   /   paired 95% intervals")
    forest(p, 315, [("7 parameters  ·  add acceleration", a, BLUE),
                    ("9 parameters  ·  add derivatives", b, SEA)],
           -2, 12, [-2, 0, 3, 6, 9, 12], gap=40, layout=172, right=130)
    p.block(L, 403, "Each comparison uses the same stars on the two sides. The two rows refer "
            "to different catalogue classes. Only the seven-parameter comparison was the primary test.",
            size=9.55, color=DIM, bottom=444)
    p.line(L, 459, R, 459)
    for top, word, title, txt, col in [
        (478, pp(a.gain), "Seven parameters   /   uncertain RV gain",
         f"Adding acceleration to the RV fit changed passes from {comma(a.before)} to "
         f"{comma(a.after)} of {comma(a.n)} stars. The {a.gains} gains and {a.losses} losses "
         f"give an exact two-sided p of {a.p:.3f}.", BLUE),
        (563, pp(b.gain), "Nine parameters   /   clearer predictive gain",
         f"On {comma(b.n)} stars, restoring the two derivatives raised passes from {b.before} "
         f"to {b.after}. Both fits used the same scan response. The full model also passed "
         f"the joint RV and sky test for {comma(n.nominal)} stars.", SEA),
        (648, f"{s.pair35}/{s.expanded}", "Forecast success can leave the pole ambiguous",
         f"Of {s.expanded} seven-parameter stars that passed for every orbit in the expanded "
         f"test, {s.pair35} still admitted two passing orbital poles more than 35° apart.", RUST)]:
        p.txt(L, top+3, word, 20.8, col, True, width=95, minsize=17)
        p.txt(L, top+32, "percentage points" if top < 640 else "stars with pairs", 8.4, DIM)
        p.txt(L+111, top, title, 10.6, INK, True, width=B-111)
        p.block(L+111, top+19, txt, B-111, size=9.9, leading=14.1, bottom=top+73)
    p.line(L, 733, R, 733)
    p.block(L, 748, "The independent orbit reference remained sealed. These tests measure prediction "
            "and the range of acceptable solutions. They cannot confirm the true orbital elements.",
            size=9.9, color=DIM, leading=14.1, bottom=783)
    p.save(pdf)


def design(pdf, d):
    p = Page(2, "Study design", "Inputs and coverage     /     coverage.csv    ·    METHODS.md")
    p.heading("Who enters the comparison?",
              "The Gaia crossmatch contains 9,159 probable matches. We keep the 7,200-star extension "
              "separate from the earlier sample of 1,959 stars.")
    p.sub(173, "From catalogue selection to eligible forecasts", "One count per star")
    rows = []
    for k, co in [(7, "extension"), (7, "earlier"), (9, "extension"), (9, "earlier")]:
        r = select(d["coverage"], degree=k, cohort=co)
        rows.append([f"{k}   /   {co.capitalize()}"] + [comma(r[v]) for v in ("roster", "trained", "rv", "sky", "joint")])
    p.table(198, ["Class and cohort", "Roster", "Trained", "RV test", "Sky test", "Both"],
            [132, 77, 77, 75, 75, 75], rows, accent=(0, 2))
    p.block(L, 330, "The roster selects single-lined binaries with catalogue periods of at least "
            "one year. Fits use Gaia DR4 epoch RVs and Gaia DR3 astrometry, with no catalogue "
            "orbit as a starting point. Seven parameters include five standard terms and two "
            "sky accelerations. Nine also include both acceleration derivatives.",
            size=10.1, leading=14.4, bottom=399)
    p.sub(410, "A fixed early fit faces two later time windows")
    for left, right, color, name, detail in [
        (L, 231, BLUE, "Early training", "Through J2017.4041495"),
        (242, 389, SEA, "Intermediate", "Through J2019.0"),
        (400, R, RUST, "Final", "After a second gap")]:
        p.box(left, 437, right-left, 24, color)
        p.txt((left+right)/2, 444, name, 9.2, WHITE, True, "center")
        p.txt((left+right)/2, 469, detail, 8.85, DIM, align="center")
    p.block(L, 496, "Each gap is seven days. The full holdout starts after the first gap. The short "
            "solution keeps its early zero point and secular drift in both segments. A separate long fit "
            "adds velocities through J2019.0 before the final test. The timeline is schematic.",
            size=10.1, leading=14.4, bottom=555)
    p.sub(572, "What counts as a successful prediction?")
    p.block(L, 597, "Training requires at least 12 velocities in eight visit groups over 1.5 years. "
            "A velocity test needs at least three measurements spanning 0.2 year. The full sky test "
            "needs at least 13 scans spanning 1.5 years and adequate rank after nuisance removal.",
            size=10.05, leading=14.4, bottom=656)
    p.note(671, 103, "The same orbit must pass in both channels",
            "Mean absolute error (MAE) must improve on a velocity offset plus secular drift, or on zero "
           "motion after removing sky nuisance terms. The fitted phase must also rank in the "
           "best 12 of 128 shifts, with ties counted against it. Missing coverage is excluded. "
           "Joint success requires both criteria in each channel.")
    p.save(pdf)


def time_windows(pdf, d):
    p = Page(3, "Prediction   /   velocity", "Forecasts     /     rv.csv    ·    errors.csv    ·    coverage.csv")
    p.heading("Does the RV gain last?",
              "The short fit is frozen. A star enters the final and intermediate comparison below "
              "only when both segments have sufficient velocities.")
    p.sub(174, "Paired RV passes in the extension", "Count changes and percentage points")
    rows = []
    for k, window, label in [(7, "later", "7   Full holdout"), (7, "both", "7   Both segments"),
                             (9, "later", "9   Full holdout"), (9, "middle_common", "9   Intermediate"),
                             (9, "final_common", "9   Final"), (9, "both", "9   Both segments")]:
        r = contrasts(d, k, window=window)
        rows.append([label, comma(r.n), pair(r), f"{r.gains} / {r.losses}",
                     pp(r.gain), limits(r)])
    p.table(199, ["Class   /   dates", "Stars", "Passes", "Gain / loss", "Change", "95% interval"],
            [119, 49, 90, 69, 60, 124], rows, height=23.5, accent=(2, 5), size=9.35)
    p.block(L, 375, "Seven compares RV alone with RV plus acceleration. Nine compares fits without "
            "and with the derivatives. The two-segment test requires a pass in each segment. The "
            "full holdout uses all eligible stars and a single rank over all later velocities.",
            size=9.6, color=DIM, bottom=421)
    p.sub(437, "How much did the errors change?", "Median MAE in km/s")
    rows = []
    for k, win, label in [(7, "later", "7   Full holdout"), (9, "later", "9   Full holdout"),
                           (9, "final_common", "9   Final, common set")]:
        e = select(d["errors"], cohort="extension", degree=k, window=win,
                   first="rv" if k == 7 else "masked", second="tied")
        rows.append([label, f"{e.mae_before:.3f}", f"{e.mae_after:.3f}",
                     signed(e.median_delta, 3).replace("−0.000", "0.000").replace("+0.000", "0.000"),
                     f"{comma(e.mae_win)} / {comma(e.mae_loss)}"])
    p.table(462, ["Class   /   dates", "Before", "After", "Paired Δ", "Lower / higher"],
            [157, 66, 66, 93, 129], rows, height=22.8)
    p.block(L, 566, "Paired Δ is the median of within-star changes. Lower and higher count individual "
            "errors moving by more than 10⁻⁷ km/s. Ties can be numerous in the seven-parameter fit.",
            size=9.4, color=DIM, bottom=611)
    a = contrasts(d, threshold="top5")
    b = contrasts(d, threshold="top20")
    m = contrasts(d, threshold="matched")
    v = contrasts(d, first="rv")
    p.note(621, 87, "Can a different rank rule explain the derivative gain?",
           f"The nine-parameter change is {pp(a.gain)} points at rank 6/128, {pp(b.gain)} "
           f"at 25/128 and {pp(m.gain)} at 48/512. This last cutoff matches 12/128 exactly. "
           f"With RV alone, {v.before} of {comma(v.n)} stars passed the original test.")
    e7, e9 = [contrasts(d, k, cohort="earlier") for k in (7, 9)]
    p.block(L, 725, f"In the earlier cohort, passes changed from {e7.before} to {e7.after} of {comma(e7.n)} "
            f"for seven parameters and from {e9.before} to {e9.after} of {comma(e9.n)} for nine. "
            "The two cohorts have different selection and observing histories.",
            size=9.7, color=DIM, bottom=781)
    p.save(pdf)


def seven_page(pdf, d):
    p = Page(4, "Seven parameters   /   alternatives", "Seven-parameter sample     /     seven.csv    ·    late_sky.csv    ·    resolution.csv")
    s = select(d["seven"], cohort="extension")
    p.heading("How many forecasts survive?",
              "A single velocity curve can correspond to several orientations. The pole is the "
              "directed normal to the orbit. Prediction and pole precision ask different questions.")
    p.sub(171, "Stars passing for every retained orbit", f"Same {comma(s.tested)} stars throughout")
    entries = [("Returned solution", s.returned, BLUE),
               ("All fixed-curve orientations", s.every_fixed, BLUE),
               ("Add period alternatives", s.fixed_and_period, SEA),
               ("Add angular alternatives", s.angular, SEA),
               ("Add their other orientations", s.expanded, SEA)]
    for j, (label, n, color) in enumerate(entries):
        y = 207 + 30*j
        p.txt(L, y, label, 9.65, INK, width=159)
        p.box(L+162, y+.5, 253, 10.2, FILL)
        p.box(L+162, y+.5, 253*n/s.returned, 10.2, color)
        p.txt(R, y-.3, f"{n}   ({pct(n, s.tested)})", 9.4, color, True, "right")
    r = select(d["resolution"], degree=7, cohort="extension", rule="point", first="equal", second="fine")
    p.block(L, 358, "Every retained orbit must pass in RV and sky at ranks ≤12/128 and ≤51/512. "
            f"At 512 phases alone, {r.before} returned fits pass at rank 48 and {r.after} at 51. "
            "Trials allow nine extra χ² units. Period ratios start at 1.10 in either direction.",
            size=9.8, color=DIM, bottom=414)
    p.sub(429, f"How far apart are passing poles for those {s.expanded} stars?")
    p.table(454, ["Pole separation", "Same signed RV curve", "Allow refitting", "Conservative count"],
            [124, 140, 104, 143],
            [[f"Over {k}°", int(s[f"same_rv{k}"]), int(s[f"pair{k}"]),
              int(s[f"conservative{k}"])] for k in (30, 35, 45)], height=22.4, accent=(1,))
    p.block(L, 557, "A pair more than 30° apart cannot share a cone of radius 15°. The conservative "
            "column retains previously wide pairs or successful wider fits with a convergence flag. "
            "All pair counts use the nominal relation between photocentre and RV motion.",
            size=9.75, color=DIM, bottom=611)
    a = select(d["late_sky"], cohort="extension", metric="joint128")
    p.note(625, 85, "Later astrometry helps choose between possible poles",
           f"With RVs through J2019.0, using intermediate scans to select the pole changed final "
           f"joint passes from {a.before} to {a.after} of {comma(a.n)} ({a.gains} gains, {a.losses} "
           f"losses). The change was {pp(a.gain)} points, with a paired interval of {limits(a)}.")
    p.block(L, 728, f"Reversing the RV sign raised training cost by more than nine units for all "
            f"{comma(s.trained)} stars. Yet {comma(s.multiple)} had multiple orientations at fixed "
            f"RV, and {comma(s.period_rival)} admitted a period rival within the same budget.",
            size=9.9, color=DIM, bottom=780)
    p.save(pdf)


def competition(data, target, method="all", budget=9, cohort="extension", subset="all"):
    return select(data["rivals"], cohort=cohort, target=target, method=method,
                  budget=budget, subset=subset)


def rivals(pdf, d):
    p = Page(5, "Nine parameters   /   training", "Training sensitivity     /     rivals.csv    ·    numerics.csv")
    p.heading("Which alternatives survive?",
              "The two acceleration derivatives add information about how the sky motion changes. "
              "Masking them keeps the stars, scan geometry and early RVs fixed.")
    n = competition(d, "p15").n
    p.sub(172, "Stars with a competing solution", f"Extension   /   {comma(n)} trained")
    p.dot(L+4, 205, 3.4, BLUE)
    p.txt(L+14, 200, "Derivatives masked", 9.2, BLUE, True)
    p.dot(L+146, 205, 3.4, SEA)
    p.txt(L+156, 200, "Derivatives included", 9.2, SEA, True)
    p.txt(R, 200, "Share of trained stars", 8.7, DIM, align="right")
    x0, x1 = L+152, R-102
    for tick in range(0, 101, 25):
        x = x0 + (x1-x0)*tick/100
        p.line(x, 226, x, 375, LINE, .6)
        p.txt(x, 383, str(tick)+"%", 8.2, DIM, align="center")
    for j, (target, method, name) in enumerate([
            ("p15", "fixed", "Fixed RV   /   >15°"),
            ("p15", "all", "Refit allowed   /   >15°"),
            ("p30", "all", "Refit allowed   /   >30°"),
            ("period", "all", "Period factor ≥1.10")]):
        r = competition(d, target, method)
        y = 243+38*j
        a, b = [x0+(x1-x0)*k/r.n for k in (r.before, r.after)]
        p.txt(L, y-5, name, 9.7, INK)
        p.line(a, y, b, y, "#9CB8BD", 2.5)
        p.dot(a, y, 4.2, BLUE, WHITE)
        p.dot(b, y, 4.2, SEA, WHITE)
        p.txt(R, y-5, f"{pct(r.before, r.n)} → {pct(r.after, r.n)}", 9.1, INK, True, "right")
    p.block(L, 414, "The fixed-curve check preserves the fitted parallax and acceleration projections. "
            "Refitting also lets the velocity curve, orientation and parallax move. Each model has its "
            "own reference fit and cost. Every point shown is within nine training cost units.",
            size=9.8, color=DIM, bottom=473)
    p.sub(488, "Sensitivity to the allowed extra cost", "Full fit   /   rival counts")
    records = []
    for name, key in [("Pole beyond 15°", "p15"), ("Pole beyond 30°", "p30"),
                      ("Period factor ≥1.10", "period")]:
        values = [competition(d, key, budget=k).after for k in [1, 9, 25]]
        rec = competition(d, key, method="recentered")
        dia = competition(d, key, method="diameter")
        records.append([name, *[comma(v) for v in values], comma(rec.after), comma(dia.after)])
    p.table(512, ["Alternative", "Δ ≤ 1", "Δ ≤ 9", "Δ ≤ 25", "Original + rival", "Any pair"],
            [150, 60, 64, 65, 85, 87], records, height=22.8)
    p.block(L, 616, "The last two columns allow nine above the lowest cost found. One requires the "
            "original and a rival. The other allows any two points. These limits have no assigned "
            "confidence level. A boundary point need not be a separate minimum.",
            size=9.7, color=DIM, bottom=666)
    a = competition(d, "p15")
    b = competition(d, "period")
    p.note(687, 88, "What changes when the derivatives are restored?",
           f"The rate of pole rivals beyond 15° changes by {pp(a.gain)} percentage points "
           f"(95% interval {limits(a)}). For period rivals the change is {pp(b.gain)} "
           f"points ({limits(b)}). A finite search can miss further alternatives.")
    p.save(pdf)


def full_forecasts(pdf, d):
    p = Page(6, "Nine parameters   /   forecasts", "Joint predictions     /     channels.csv    ·    nine.csv    ·    resolution.csv")
    p.heading("Can two different orbits pass?",
              "For every saved full-fit alternative within the cost budget, we repeat the RV and sky "
              "tests at the original dates. A passing pair needs two complete, successful orbits.")
    p.sub(172, "Point forecasts with and without derivatives", "Extension   /   128 phases")
    rows = []
    for key, name in [("rv", "Velocity"), ("sky", "Sky motion"), ("joint", "Both channels")]:
        c = select(d["channels"], cohort="extension", channel=key)
        rows.append([name, comma(c.n), comma(c.before), comma(c.after), f"{c.gains} / {c.losses}",
                     pp(c.gain)])
    p.table(196, ["Test", "Stars", "Masked", "Full", "Gain / loss", "Change, pp"],
            [119, 68, 80, 72, 84, 88], rows, height=24, accent=(2,))
    p.block(L, 305, f"The masked joint count is {comma(c.before)} for the returned orientation. "
            f"Allowing any of its fixed-velocity orientations to pass raises that count to "
            f"{comma(c.any_masked)}. This optimistic hindsight choice still trails the full fit. "
            "It cannot serve as a prospective selection rule.",
            size=10.1, color=DIM, bottom=373)
    a = select(d["nine"], cohort="extension", rule="joint128")
    b = select(d["nine"], cohort="extension", rule="grids")
    p.sub(386, f"Among the {a.nominal} successful full forecasts", "Each row counts stars")
    rows = []
    for label, key in [("Pole >15°, fixed RV curve", "fixed_p15"),
                       ("Pole >15°, refit allowed", "p15"), ("Pole >30°, refit allowed", "p30"),
                       ("Period factor ≥1.10", "period")]:
        rows.append([label, comma(a[key+"_fit"]), comma(a[key+"_pass"]),
                     comma(a[key+"_all"])])
    p.table(413, ["Alternative", "Rival fits", "Rival also passes", "All pass¹"],
            [197, 85, 129, 100], rows, height=24, accent=(2,))
    p.block(L, 548, "¹ Stars with that kind of rival for which every saved orbit within budget "
            "passes. Rows overlap. For example, a period rival may also move the pole. "
            "The first row fixes the signed velocity curve and the three fitted sky projections.",
            size=9.8, color=DIM, bottom=597)
    r = select(d["resolution"], degree=9, cohort="extension", rule="point", first="equal", second="fine")
    p.block(L, 610, f"At 512 phases alone, {r.before} returned fits pass at rank 48 and {r.after} at 51. "
            f"Requiring both grids leaves {b.nominal} passing points. Every saved orbit passes "
            f"both grids for {b.all_pass} stars, including {b.all_and_clear} with neither kind of rival.",
            size=10.0, bottom=657)
    p.note(679, 95, "A prediction can survive while its interpretation changes",
           f"In {comma(a.p30_pass)} systems a pole more than 30° away also passes the joint test. "
           f"In {comma(a.period_pass)} systems another period passes. These are lower bounds "
           "from the finite search. Other successful fits can exist between the sampled points "
           "or in undiscovered regions.", warm=True)
    p.save(pdf)


def stability(pdf, d):
    p = Page(7, "Longer baseline   /   stability", "Later refits     /     stability.csv    ·    warnings.csv    ·    more_rv.csv")
    p.heading("What changes with more RVs?",
              "The longer fit uses velocities through J2019.0. We compare it with the original "
              "nine-parameter solution. Only the early fit determines each warning.")
    p.sub(173, "How often does the returned solution move?", "Extension   /   by early warning")
    y = 222
    p.dot(L+5, y-15, 3.5, RUST)
    p.txt(L+14, y-20, "With a warning", 9, RUST, True)
    p.dot(L+141, y-15, 3.5, BLUE)
    p.txt(L+150, y-20, "Without a warning", 9, BLUE, True)
    for j, (k, lab) in enumerate([("p15", "Pole beyond 15°"), ("p30", "Pole beyond 30°"),
                                   ("period", "Period factor ≥1.10")]):
        a = select(d["warnings"], target=k, cohort="extension", subset="all")
        dy = y+12+j*48
        p.txt(L, dy+1, lab, 9.7, INK, True)
        for level, col in enumerate([RUST, BLUE]):
            key = ["warned", "clear"][level]
            n, changes = a[key], a[key+"_change"]
            top = dy-6+level*15
            p.box(L+130, top, 224, 8.4, FILL)
            p.box(L+130, top, 224*changes/n, 8.4, col)
            p.txt(R, top-1, f"{frac(changes, n)}    ({pct(changes, n)})", 9.1, col, True, "right")
    w = select(d["warnings"], cohort="extension", subset="all", target="either")
    p.block(L, 379, "A warning means an early rival within nine cost units. With more RVs, "
            f"{frac(w.warned_change, w.warned)} flagged fits crossed a pole or period threshold, "
            f"compared with {frac(w.clear_change, w.clear)} without a warning. The bars show "
            "the fraction moving past each individual limit.",
            size=9.8, color=DIM, bottom=436)
    p.sub(450, "Early fits grouped by the rivals found", "15° and 1.10 limits")
    rows = []
    for key, lab in [("neither", "Neither"), ("pole_only", "Pole only"),
                     ("period_only", "Period only"), ("both", "Both"), ("all", "All stars")]:
        a = select(d["stability"], category=key, cohort="extension", subset="all")
        rows.append([lab, comma(a.trained), frac(a.joint, a.later), comma(a.neither_move),
                     comma(a.unchanged_joint)])
    p.table(473, ["Early rival", "Trained", "Joint pass / tested", "Stable", "Stable and pass"],
            [104, 77, 135, 79, 116], rows, height=21.5, accent=(4,))
    p.block(L, 615, "Stable means the later pole changes by at most 15° and the period changes by "
            "less than a factor 1.10. The joint pass uses the original short fit on the full holdout. "
            "Shared data can make both solutions agree even if both are biased.",
            size=9.7, color=DIM, bottom=666)
    b = select(d["more_rv"], cohort="extension", subset="all", category="all")
    p.note(683, 92, "Forecasts after J2019.0 on exactly the same dates",
           f"For {comma(b.n)} eligible stars, the early fit passed {comma(b.before)} RV tests "
           f"and the longer fit passed {comma(b.after)}. The paired change was {pp(b.gain)} "
           f"points ({limits(b)}). The two median errors were {b.mae_before:.2f} and "
           f"{b.mae_after:.2f} km/s, respectively.")
    p.save(pdf)


def scale_page(pdf, d):
    p = Page(8, "Physical sensitivity   /   scale", "Sensitivity to photocentre motion     /     photocentre.csv    ·    seven.csv")
    p.heading("What if the photocentre moves less?",
              "A luminous companion can pull the centre of light toward the centre of mass. "
              "We test two smaller angular signals for the same physical RV scale.")
    def scale(eta, subset="all", cohort="extension"):
        return select(d["photocentre"], cohort=cohort, subset=subset, minimum_eta=eta)
    a, b, c = [scale(x) for x in [1, .95, .80]]
    p.note(173, 98, "Start with the apparently narrow nine-parameter fits",
           f"Only {a.trained} of 2,386 extension stars had neither a pole rival beyond 15° nor "
           "a period rival by a factor of 1.10. This selection uses early data alone. A new "
           "search at the original scale checks whether further optimization itself reveals "
           "additional alternatives.")
    p.sub(298, "How many stars acquire a rival?", "Nested scale sets   /   cost allowance 9")
    rows = []
    for lab, r in [("100% only", a), ("Add 95%", b), ("Also add 80%", c)]:
        rows.append([lab, int(r.pole), int(r.period), int(r.rival), int(r.passing_pair),
                     int(r.pair_recentered)])
    p.table(324, ["Scale set", "Pole", "Period", "Either", "Passing pair", "Stricter pair"],
            [105, 50, 64, 57, 119, 116], rows, height=24, accent=(2,))
    p.block(L, 434, f"Pole and period counts overlap. For a passing pair, one of the {a.returned} "
            "successful original points and a rival must both pass the joint test at 128 phases. "
            "The stricter version also puts both points within nine of the lowest cost found "
            "across the included scales.",
            size=9.9, color=DIM, bottom=499)
    p.sub(517, "Can a better fit change the reference?")
    p.block(L, 544, f"Across all three scales, {c.outside} original points exceed the lowest cost "
            f"found by more than nine. Among the remaining stars, {c.recentered} have a rival within "
            f"nine of that lower cost. Of {c.survives} stars still without one, "
            f"{c.pass_and_survives} also pass the original joint test.",
            size=10.15, bottom=604)
    s = scale(.80, "strict")
    e = scale(.80, cohort="earlier")
    p.block(L, 614, f"After removing edge fits, numerical warnings, large cost improvements and "
            f"poor fits, {s.rival} of {s.trained} extension stars have a rival relative to the "
            f"original cost. Before those cuts, the earlier cohort gives {e.rival} of {e.trained}.",
            size=10.15, bottom=670)
    p.note(685, 89, "What these scale changes mean",
           "The factors multiply the photocentre axis relative to the axis inferred from the RV "
           "component. They are hypothetical. No light ratio was measured. Additional companions "
           "or a different relative motion could produce other solutions.", warm=True)
    p.save(pdf)


def audit(pdf, d):
    p = Page(9, "Validation   /   scope", "Reproduction     /     METHODS.md    ·    verify.py    ·    orbit_checks.py    ·    make_report.py")
    p.heading("How strong is the evidence?",
              "Independent numerical checks address implementation error. The physical assumptions "
              "and the catalogue selection still limit the conclusions.")
    p.sub(174, "Reconstructing the fixed-curve orientations", "Both cohorts combined")
    rows = []
    for k, mode, label in [(7, "tied", "Seven"), (9, "masked", "Nine, masked"), (9, "tied", "Nine, full")]:
        x = d["roots"].query("degree == @k and model == @mode")
        rows.append([label]+[comma(x[z].sum()) for z in ("trained", "saved", "found", "no_match", "changed15")])
    p.table(197, ["Fit", "Stars", "Stored roots", "Bracketed", "Disagree¹", "15° change¹"],
            [112, 62, 86, 81, 83, 87], rows, height=22.6)
    p.block(L, 302, "¹ Stars with differing root sets or a changed 15° decision. The second solver "
            "uses the scan projections and brackets inclinations. Near-tangencies or ill-conditioned "
            f"cases triggered warnings in {comma(d['roots'].warning.sum())} fits, even though the counts agree.",
            size=9.7, color=DIM, bottom=354)
    z = d["numerics"]
    s = select(d["seven"], cohort="extension")
    b = select(d["numerics"], cohort="extension", model="full")
    p.sub(375, "Numerical scope and physical limits")
    for y, label, body in [
        (405, "Finite search",
         f"A second Kepler solver checked {comma(z.trials.sum())} saved costs. A separate "
         "512-phase calculation confirmed 400 sampled forecasts. For "
         f"{comma(b.better1)} of {comma(b.trained)} full extension fits, a new point lowered "
         "the cost by more than one. No search guarantees a global minimum."),
        (485, "Physical scale",
         f"The photocentre may move less than the star producing the RV. Including available "
         f"alternatives within 5%, 10% and 20% of the nominal scale left {s.scale5}, {s.scale10} "
         f"and {s.scale20} of the {s.expanded} seven-parameter passes. Some scales have no exact inverse."),
        (566, "Uncertainty",
         "Intervals resample paired stars 20,000 times. The exact test conditions on discordances. "
         "The derivative, window and stability tests are exploratory. No adjustment was made for "
         "multiple tests, shared calibration errors or sample selection.")]:
        p.txt(L, y+1, label, 10.2, INK, True)
        p.block(L+105, y, body, B-105, size=9.92, leading=14.4, bottom=y+66)
    p.note(657, 113, "What to report for an individual system",
           "Keep the acceptable periods and pole directions together with the signed velocity curve. "
           "Separate a useful prediction from a claim of orbit recovery. External astrometry, a light "
           "ratio or an independent orbit could distinguish alternatives. None was used here to decide "
           "which solution is physically correct. The accompanying tables and scripts let readers "
           "check the counts and numerical examples without source-level observations.", size=9.8)
    p.save(pdf)


def overview(target, preview=None):
    """A compact figure for the repository front page."""
    d = tables()
    mpl.rcParams["svg.hashsalt"] = "rv-acceleration-study"
    fig = Figure(figsize=(10.4, 4.83), facecolor=WHITE)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1000)
    ax.set_ylim(465, 0)
    ax.axis("off")

    def label(x, y, s, size, color=TEXT, bold=False, align="left", family=SANS):
        ax.text(x, y, s, size=size, weight="bold" if bold else "normal", color=color,
                ha=align, va="center", family=family)

    ax.axhspan(0, 5, color=SEA, linewidth=0)
    label(30, 35, "GAIA    /    NINE-PARAMETER EXTENSION", 9.4, SEA, True)
    label(30, 77, "Where does the orbital ambiguity remain?", 20.2, INK, True, family=SERIF)
    label(30, 114, "Share of 2,386 trained stars with a competing fit within nine extra units of training χ²",
          11, DIM)
    for x, color, text in [(35, BLUE, "Derivatives masked"), (278, SEA, "Derivatives included")]:
        ax.scatter(x, 157, s=62, color=color, zorder=3)
        label(x+16, 157, text, 10.1, color, True)
    left, right = 320, 786
    for t in [0, 25, 50, 75, 100]:
        x = left + (right-left)*t/100
        ax.plot([x, x], [187, 368], color=LINE, lw=.75)
        label(x, 386, f"{t}%", 9.0, DIM, align="center")
    for j, (name, key, method) in enumerate([
            ("Pole >15° at fixed RV", "p15", "fixed"),
            ("Pole >15° after refitting", "p15", "all"),
            ("Pole >30° after refitting", "p30", "all"),
            ("Period factor ≥1.10", "period", "all")]):
        q = competition(d, key, method)
        y = 207 + 47*j
        label(30, y, name, 10.6, INK, True)
        x1, x2 = [left+(right-left)*n/q.n for n in [q.before, q.after]]
        ax.plot([x1, x2], [y, y], lw=3, color="#B4CACF", solid_capstyle="round")
        for x, col in [(x1, BLUE), (x2, SEA)]:
            ax.scatter(x, y, s=82, color=col, edgecolors=WHITE, linewidths=1, zorder=3)
        label(969, y, f"{pct(q.before,q.n)} → {pct(q.after,q.n)}", 10.8, INK, True, "right")
    ax.axhspan(411, 465, color=TINT, linewidth=0)
    n_pole = competition(d, "p15").after
    n_period = competition(d, "period").after
    label(30, 438, f"With derivatives, {comma(n_pole)} stars admit a pole rival beyond 15° "
          f"and {comma(n_period)} admit a period rival.", 11.3, SEA, True)
    fig.savefig(target, format="svg", metadata={"Date": None, "Creator": "Gaia RV and acceleration study"})
    if preview is not None:
        fig.savefig(preview, format="png", dpi=112)
    fig.clear()


def render(target):
    d = tables()
    meta = {"Title": "Can Gaia accelerations pin down an orbit?",
            "Subject": "Signed radial velocities, astrometric acceleration and Keplerian alternatives",
            "Creator": "Gaia RV and acceleration study", "CreationDate": None, "ModDate": None}
    with PdfPages(target, metadata=meta) as pdf:
        for page in (opening, design, time_windows, seven_page, rivals, full_forecasts,
                     stability, scale_page, audit):
            page(pdf, d)
    print(f"Wrote {target.name}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=ROOT / ("recreated_" + PDF))
    cli.add_argument("--figure", type=Path, default=ROOT / "recreated_orbit_constraints.svg")
    cli.add_argument("--preview", type=Path)
    opts = cli.parse_args()
    render(opts.output)
    overview(opts.figure, opts.preview)
