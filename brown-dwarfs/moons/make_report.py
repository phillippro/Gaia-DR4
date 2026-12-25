"""Build a compact vector PDF from the verified companion search tables."""
import argparse
import csv
import json
from math import cos, log10, radians, sin
from pathlib import Path

from matplotlib import get_data_path
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parent
W, H = A4
L, R = 43, W - 43
BODY = R - L
NAVY = "#162F45"
TEXT = "#233D51"
TEAL = "#006B61"
JADE = "#E0F2EC"
AMBER = "#A94210"
BLUE = "#3C598F"
PALE = "#F0F5F7"
GREY = "#526C7C"
RULE = "#D4E0E4"
WHITE = "#FFFFFF"
MUTED = "#8FA4B1"
J17 = "4111704752338441856"
DENIS = "6616442994033876480"
B16 = "5809399363316630912"
WIDE = "6212595980924278144"
AREA = Path(get_data_path()) / "fonts/ttf"
for k, filename in [
    ("Sans", "DejaVuSans"),
    ("Bold", "DejaVuSans-Bold"),
    ("Title", "DejaVuSerif"),
    ("Code", "DejaVuSansMono"),
]:
    pdfmetrics.registerFont(TTFont(k, str(AREA / (filename + ".ttf"))))


def width(text, font="Sans", size=10):
    return pdfmetrics.stringWidth(str(text), font, size)


def clean(s):
    return str(s).replace("−", "-").replace("–", "-").replace("—", "-").replace("‑", "-")


def percent(x):
    v = 100.0 * float(x)
    return ("%.2f" % v).rstrip("0").rstrip(".") + "%"


class Brief:
    def __init__(self, results, path):
        self.results = results
        path.parent.mkdir(exist_ok=True, parents=True)
        self.c = Canvas(str(path), pagesize=A4, pageCompression=1, invariant=1)
        self.c.setTitle("Exomoons around Gaia-resolved brown dwarf companions")
        self.c.setAuthor("Gaia DR4 companion study")
        self.c.setSubject("Astrometric search, signal checks and injection recovery")
        self.n = 0
        self.by_id = {r["source_id"]: r for r in self.read("companions")}
        self.all = self.read("combined")
        self.keys = {r["source_id"]: r for r in self.all}
        self.guide = {
            (float(r["period_d"]), float(r["moon_mj"])): r
            for r in self.read("expanded_sensitivity")
            if r["scope"] == "expanded"
        }
        assert len(self.all) == 99 and len(self.by_id) == 136
        self.warnings = []

    def read(self, name):
        with (self.results / (name + ".csv")).open(newline="") as f:
            return list(csv.DictReader(f))

    def text(self, x, y, message, size=10, font="Sans", colour=TEXT, align="left", maxw=None):
        s = clean(message)
        w = width(s, font, size)
        if align == "center":
            x -= w / 2
        elif align == "right":
            x -= w
        if x < L - 14 or x + w > R + 14 or y > H - 17 or (maxw is not None and w > maxw + 0.2):
            self.warnings.append((self.n, s, round(x, 1), round(y, 1), round(w, 1), maxw))
        self.c.setFillColor(HexColor(colour))
        self.c.setFont(font, size)
        self.c.drawString(x, H - y, s)
        return w

    def para(self, x, y, w, message, size=10.1, leading=14.7, colour=TEXT, bottom=783, font="Sans"):
        line = ""
        for word in clean(message).split():
            nxt = (line + " " + word).strip()
            if width(nxt, font, size) > w and line:
                self.text(x, y, line, size, font, colour, maxw=w)
                y += leading
                line = word
            else:
                line = nxt
        if line:
            self.text(x, y, line, size, font, colour, maxw=w)
        if y > bottom + 0.2:
            self.warnings.append(
                (self.n, "paragraph ends at", y, "expected at most", bottom, message[:36])
            )
        return y + leading

    def line(self, x1, y1, x2, y2, colour=RULE, weight=0.7, dash=False):
        self.c.setStrokeColor(HexColor(colour))
        self.c.setLineWidth(weight)
        if dash:
            self.c.setDash(3, 2)
        self.c.line(x1, H - y1, x2, H - y2)
        self.c.setDash()

    def dot(self, x, y, colour, r=2.3, edge=WHITE):
        self.c.setFillColor(HexColor(colour))
        self.c.setStrokeColor(HexColor(edge))
        self.c.setLineWidth(0.5)
        self.c.circle(x, H - y, r, stroke=1, fill=1)

    def box(self, x, y, w, h, colour):
        self.c.setFillColor(HexColor(colour))
        self.c.rect(x, H - y - h, w, h, fill=1, stroke=0)

    def label(self, x, y, tag, colour=TEAL):
        self.text(x, y, tag.upper(), 8.2, "Bold", colour)

    def heading(self, y, title):
        self.text(L, y, title, 13.5, "Bold", NAVY, maxw=BODY)

    def start(self, section, title):
        self.n += 1
        self.c.bookmarkPage(str(self.n))
        self.c.addOutlineEntry(section, str(self.n))
        self.label(L, 34, "Gaia DR4   /   Brown dwarf companions")
        self.text(R, 34, section, 9, "Bold", NAVY, "right")
        self.line(L, 46, R, 46, TEAL, 1.35)
        self.text(L, 83, title, 23, "Title", NAVY, maxw=BODY)
        self.line(L, H - 44, R, H - 44)
        self.text(
            L, H - 27, "24 DEC 2026    /    OBSERVATIONAL STUDY WITH SIMULATIONS", 7.7, "Bold", GREY
        )
        self.text(R, H - 27, f"{self.n:02d}   /   11", 8.2, "Bold", NAVY, "right")

    def finish(self):
        self.c.showPage()

    def source(self, x, y, label, url):
        m = self.text(x, y, label, 8.45, "Sans", BLUE)
        self.line(x, y + 2, x + m, y + 2, BLUE, 0.35)
        self.c.linkURL(url, (x, H - y - 3, x + m, H - y + 9), relative=0, thickness=0)
        return x + m + 18

    def simple_table(self, y, columns, rows, height=21, font=9.3, emphasis=None):
        # Each column is (title, width, alignment, typeface).
        assert abs(sum(c[1] for c in columns) - BODY) < 1.0
        self.box(L, y, BODY, height, PALE)
        for j, row in enumerate([[c[0] for c in columns]] + rows):
            x = L
            top = y + j * height
            if j and emphasis and j in emphasis:
                self.box(L, top, BODY, height, JADE)
            for cell, (_, w, align, face) in zip(row, columns):
                t = "Bold" if j == 0 else face
                self.text(
                    x + ({"left": 6, "right": w - 6, "center": w / 2}[align]),
                    top + height * 0.5 + 3,
                    cell,
                    min(font, 8.2) if j == 0 else font,
                    t,
                    NAVY if j == 0 else TEXT,
                    align,
                    maxw=w - 10,
                )
                x += w
            self.line(L, top + height, R, top + height, RULE, 0.5)
        return y + height * (1 + len(rows))

    def cover(self):
        self.start("Overview", "An astrometric search for exomoons")
        self.para(
            L,
            112,
            BODY,
            "We found no credible exomoon among 132 brown dwarfs and candidates in 113 systems. Gaia lists 60 of the targets in 45 resolved pairs. Two short periods merit follow-up. The best fit for J1726 exceeds our satellite limit.",
            12,
            17.2,
            NAVY,
            150,
        )
        self.line(L, 170, R, 170)
        for x, v, k in [
            (L, "7,694", "Gaia transits"),
            (L + 127, "126", "Mass-limited tests"),
            (L + 262, "9,999", "Trials per noise law"),
            (L + 397, "1%", "Survey threshold"),
        ]:
            self.text(x, 199, v, 19, "Bold", TEAL)
            self.text(x, 215, k, 8.6, "Sans", GREY)
        self.line(L, 230, R, 230)
        self.heading(258, "How large is the strongest signal in each source?")
        self.text(
            L,
            275,
            "Fitted semimajor axis divided by the largest allowed circular reflex amplitude",
            9,
            "Sans",
            GREY,
        )
        x0, x1 = L + 40, R - 7
        y0, y1 = 297, 476
        fx = lambda d: x0 + (x1 - x0) * log10(d) / log10(300.0)
        fy = lambda s: y0 + (y1 - y0) * (3.0 - log10(s)) / 4.0
        self.box(x0, fy(1), x1 - x0, y1 - fy(1), JADE)
        for v in [0.1, 1, 10, 100, 1000]:
            self.line(x0, fy(v), x1, fy(v), TEAL if v == 1 else RULE, 0.8, v == 1)
            self.text(x0 - 7, fy(v) + 2.6, f"{v:,}×", 8.2, "Sans", GREY, "right")
        for d in [1, 3, 10, 30, 100, 300]:
            self.line(fx(d), y1, fx(d), y1 + 4, GREY)
            self.text(fx(d), y1 + 15, d, 8.3, "Sans", GREY, "center")
        self.text(
            (x0 + x1) * 0.5,
            510,
            "Trial period in days   /   logarithmic axes",
            8.7,
            "Sans",
            GREY,
            "center",
        )
        highlights = {
            B16: ("2M1633 B", 9, 0.18),
            DENIS: ("DENIS 2200 A", 40, 3.1),
            WIDE: ("2M1510 B", 2.4, 2.55),
            J17: ("J1726", 8, 113),
            "149629479408410240": ("FU Tau B", 2.1, 507),
        }
        points = {}
        for r in self.all:
            if not r["host_mj"]:
                continue
            period = float(r["open_day"])
            h = 13.0 / 0.3
            cap = (
                float(r["parallax_mas"])
                * ((period / 365.25) ** 2 * (h + 13) / 1047.35) ** (1 / 3)
                * 13
                / (h + 13)
            )
            ratio = float(r["open_alpha_mas"]) / cap
            points[r["source_id"]] = (fx(period), fy(ratio))
            self.dot(fx(period), fy(ratio), MUTED, 2.5)
        assert sum(y >= fy(1.0) for x, y in points.values()) == 1
        for sid, (name, day, scale) in highlights.items():
            x, y = points[sid]
            a, b = fx(day), fy(scale)
            colour = TEAL if sid == B16 else AMBER
            self.line(
                x, y, a + (width(name, "Bold", 8.6) + 4 if x > a else -4), b - 3, colour, 0.75
            )
            self.dot(x, y, colour, 3.9)
            self.text(a, b, name, 8.6, "Bold", colour)
        self.text(x0 + 6, fy(0.52), "Within mass ceiling", 8.4, "Bold", TEAL)
        self.para(
            L,
            535,
            BODY,
            "For 92 of 93 core targets, the strongest unrestricted peak exceeds the ceiling at any host mass. We allowed up to 13 Jupiter masses and 30% of the host mass. The follow-up periods below can differ from these unrestricted peaks.",
            9.6,
            14.0,
            TEXT,
            580,
        )
        self.heading(606, "Three features worth checking")
        self.simple_table(
            622,
            [
                ("Host", 116, "left", "Bold"),
                ("Days", 65, "right", "Sans"),
                ("Assessment", BODY - 181, "left", "Sans"),
            ],
            [
                ["2M1510 B", "82.27", "Sensitive to noise assumptions and Keck velocities"],
                ["2M1633 B", "32.00", "Weakens after subtraction of the primary"],
                ["J1726", "957", "Crowded field and a likely binary-scale signal"],
            ],
            22,
            9.25,
        )
        trial = self.guide[100, 1]
        self.para(
            L,
            736,
            BODY,
            f"A one-Jupiter-mass companion at 100 days was recovered in {int(trial['correct']):,} of {int(trial['trials']):,} grouped-noise simulations. The null result leaves ample room for less massive moons.",
            10.15,
            15,
            NAVY,
            776,
            "Bold",
        )
        self.finish()

    def census(self):
        self.start("Targets", "Which companions did Gaia resolve?")
        self.para(
            L,
            111,
            BODY,
            "The wide components have separate Gaia positions. A much closer satellite would shift the centre of light of just one component. The trial host may be a brown dwarf, a very low-mass star or a young object of uncertain mass.",
            10.8,
            15.5,
            TEXT,
            150,
        )
        self.heading(180, "Selected hosts and candidates")
        self.text(
            L,
            196,
            "The first seven are benchmarks. Joint means that Gaia lists both selected IDs in one resolved-pair solution.",
            8.7,
            "Sans",
            GREY,
        )
        chosen = [
            (WIDE, "2M1510 B", "Wide tertiary"),
            ("824017070904063488", "G 196-3 B", "Young L3"),
            ("5877057330286155648", "Beta Cir B", "L1"),
            ("1341903196662424320", "G 203-50 B", "Blue L5"),
            ("6439125097428575360", "SCR J1845-6357 B", "T6"),
            ("579379032258351488", "2M0915+0422 A", "L6"),
            ("579379032258066432", "2M0915+0422 B", "L6 / L7"),
            ("5302788969816553472", "SCR 0838-5855 B", "Boundary mass"),
            (B16, "2M1633-6808 B", "M8.5"),
            ("6450595924277607040", "SIPS J2045 bright", "Early L system"),
            ("6450595924275742848", "SIPS J2045 faint", "Uncertain type"),
            ("4914632365579874432", "Delorme 1 (AB)b", "Young, low mass"),
            ("149629479408410240", "FU Tau B", "M9.25"),
            ("1384769478538401280", "2M1559+4403 B", "Lithium-bearing"),
            ("1857525389328342784", "G 210-26 B", "Candidate"),
            (J17, "J1726", "Candidate"),
        ]
        rows = []
        for sid, name, note in chosen:
            r = self.by_id[sid]
            rows.append(
                [
                    name,
                    sid,
                    format(float(r["sep_arcsec"]), ".2f"),
                    r["visits"],
                    "Yes" if r["formal_pair"] == "True" else "No",
                    note,
                ]
            )
        self.simple_table(
            211,
            [
                ("Source", 115, "left", "Bold"),
                ("Gaia DR4 ID", 122, "left", "Code"),
                ("Arcsec", 56, "right", "Sans"),
                ("Visits", 48, "right", "Sans"),
                ("Joint", 43, "center", "Sans"),
                ("Context", BODY - 384, "left", "Sans"),
            ],
            rows,
            20.7,
            8.8,
        )
        self.line(L, 211 + 20.7 * 8, R, 211 + 20.7 * 8, TEAL, 1.1)
        self.heading(594, "From 178 candidates to 132 usable time series")
        self.para(
            L,
            616,
            BODY,
            "The initial catalogues yielded 81 components. Nearby pairs, Gaia RP spectra and UltracoolSheet added 4, 5 and 9 respectively. The wider search added 33. Of 46 exclusions, 26 failed a pair or identification test and 20 lacked enough observations or coverage.",
            10,
            14.8,
            TEXT,
            665,
        )
        self.para(
            L,
            686,
            BODY,
            "Gaia lists 60 components in 45 joint pairs. The other 72 have separate positions and consistent motions and parallaxes under the survey cuts. Of the 132 time series, 107 use only single-peak visits. The remaining 25 include some multipeak visits. Six ambiguous sources have no single-host mass test.",
            10,
            14.8,
            TEXT,
            742,
        )
        self.text(
            L,
            770,
            "Page 7 lists five close pairs. The survey is incomplete for very faint or tight systems.",
            8.7,
            "Sans",
            GREY,
        )
        self.finish()

    def velocity_plot(self, x, y, w, h):
        data = [r for r in self.read("rv_predictions") if r["variant"] == "nominal"]
        pos = [r for r in data if float(r["sign"]) > 0]
        neg = [r for r in data if float(r["sign"]) < 0]
        assert len(pos) == len(neg) == 3
        x0, x1 = x + 28, x + w - 4
        yy = lambda v: y + (-8.5 - float(v)) * h / 6.6
        for value in (-9, -11, -13, -15):
            self.line(x0, yy(value), x1, yy(value))
            self.text(x0 - 5, yy(value) + 2.6, value, 8, "Sans", GREY, "right")
        self.line(x0, yy(pos[0]["mean_kms"]), x1, yy(pos[0]["mean_kms"]), GREY, 0.65, True)
        dates = [float(row["hjd_minus_2400000"]) for row in pos]
        for a, b, date in zip(pos, neg, dates):
            assert date == float(b["hjd_minus_2400000"])
            xp = x0 + (0.08 + 0.84 * (date - min(dates)) / (max(dates) - min(dates))) * (x1 - x0)
            mark = yy(a["rv_kms"])
            scale = float(a["sigma_kms"]) * h / 6.6
            self.line(xp, mark - scale, xp, mark + scale, NAVY, 1.0)
            for delta in [-scale, scale]:
                self.line(xp - 3, mark + delta, xp + 3, mark + delta, NAVY, 1.0)
            self.dot(xp, mark, NAVY, 3.6)
            self.dot(xp - 9, yy(a["fitted_rv_kms"]), TEAL, 3.6)
            self.dot(xp + 9, yy(b["fitted_rv_kms"]), AMBER, 3.6)
            self.text(
                xp, y + h + 14, int(float(a["hjd_minus_2400000"])), 8.1, "Sans", GREY, "center"
            )
        self.text((x0 + x1) / 2, y + h + 30, "HJD - 2,400,000", 8.2, "Sans", GREY, "center")
        for dx, k, c in [(0, "Keck", NAVY), (56, "Gaia +", TEAL), (120, "Gaia -", AMBER)]:
            self.dot(x0 + dx + 8, y - 13, c, 3.4)
            self.text(x0 + dx + 15, y - 10, k, 8.4, "Sans", c)

    def short(self):
        self.start("Short periods", "Two signals fail different checks")
        self.para(
            L,
            110,
            BODY,
            "The periods below come from local circular fits. Each would require a massive secondary. The conversion from angular size to mass assumes a dark companion and the stated host mass.",
            10.8,
            15.8,
            TEXT,
            145,
        )
        self.label(L, 166, "01    /    2M1510 B     ·     85 visits")
        self.heading(190, "An 82-day signal with a weak velocity match")
        self.text(L, 216, "Radial velocity (km/s)", 9, "Bold", NAVY)
        self.velocity_plot(L, 254, 236, 128)
        x = L + 258
        self.para(
            x,
            217,
            BODY - 258,
            "The 0.650 mas wobble implies 8.93 Jupiter masses around a 41.79 Jupiter mass host. This is the wide tertiary, separate from the eclipsing brown dwarf pair.",
            9.75,
            14.2,
            TEXT,
            283,
        )
        self.para(
            x,
            299,
            BODY - 258,
            "The Gaia orbit predicts a velocity span of 4.0 km/s, allowing either orientation along the line of sight. The three Keck measurements span 0.8 km/s. A constant velocity fits better.",
            9.75,
            14.2,
            TEXT,
            368,
        )
        self.para(
            x,
            385,
            BODY - 258,
            "The 82-day period survives joint parallax fits. Its significance falls when closely spaced visits are allowed to share errors.",
            9.75,
            14.2,
            TEXT,
            430,
        )
        self.line(L, 450, R, 450)
        self.label(L, 474, "02    /    2M1633-6808 B     ·     139 visits")
        self.heading(498, "A 32-day peak depends on the noise model")
        self.para(
            L,
            520,
            BODY,
            "A 0.287 mas orbit would imply 3.91 Jupiter masses for a 67.45 Jupiter mass host. Subtracting matched primary visits while fitting the primary's long orbit cuts the fixed-period score from 7.21 to 0.41. Four of five joint fits favour 16.6 or 21.5 days. All five circular fits predict the withheld data worse than smooth motion.",
            9.9,
            14.6,
            TEXT,
            573,
        )
        self.heading(609, "How often would the noise produce a higher peak?")
        r = self.keys[WIDE]
        k = self.keys[B16]
        rows = []
        for label, data, suffix in [
            ("2M1510 B", r, "source"),
            ("2M1510 B", r, "all"),
            ("2M1633 B", k, "source"),
            ("2M1633 B", k, "all"),
        ]:
            rows.append(
                [
                    label,
                    "Single target" if suffix == "source" else "93 targets",
                    percent(data["limited_wild_" + suffix]),
                    percent(data["limited_gaussian_" + suffix]),
                ]
            )
        self.simple_table(
            624,
            [
                ("Original limited search", 150, "left", "Bold"),
                ("Trials", 117, "left", "Sans"),
                ("Grouped", 118, "right", "Sans"),
                ("Independent Gaussian", BODY - 385, "right", "Sans"),
            ],
            rows,
            19.3,
            9.2,
        )
        self.para(
            L,
            746,
            BODY,
            "The grouped test resamples residuals in time blocks. The Gaussian test assumes independent visits. Both grid probabilities must fall below 1%. The velocity plot uses separate fitted offsets for both possible signs.",
            9,
            12.8,
            GREY,
            778,
        )
        self.finish()

    def location(self):
        self.label(L, 186, "01   /   Neighbours in the Gaia field")
        x, y = L + 163, 259
        scale = 23.0
        self.line(L + 9, y, L + 223, y)
        self.line(x, 204, x, 387)
        self.line(L + 8, 352, L + 8, 320, GREY)
        self.line(L + 8, 352, L + 40, 352, GREY)
        self.text(L + 4, 314, "N", 8.3, "Bold", GREY)
        self.text(L + 44, 355, "W", 8.3, "Bold", GREY)
        self.line(L + 10, 378, L + 10 + 2 * scale, 378, NAVY, 1.15)
        self.text(L + 64, 381, "2 arcsec", 8.2, "Sans", GREY)

        def point(angle, sep):
            a = radians(float(angle))
            return x - scale * sep * sin(a), y - scale * sep * cos(a)

        dxys = [(-43, 17), (-76, 5), (-23, -11)]
        for row in self.read("j1726_alignment"):
            if row["variant"] != "quadratic":
                continue
            pa = row["pa_deg"]
            if row["direction"] == "neighbour":
                r = float(row["sep_arcsec"])
                xx, yy = point(pa, r)
                i = 0 if r < 3.0 else (1 if r < 5.0 else 2)
                dx, dy = dxys[i]
                self.dot(xx, yy, BLUE, [3.25, 4.3, 6.4][i])
                self.text(
                    xx + dx,
                    yy + dy,
                    ["Red neighbour", "Southern star", "Bright pair"][i],
                    8.65,
                    "Sans",
                    BLUE,
                )
            elif row["direction"] == "fitted axis":
                self.line(*point(pa, -2.15), *point(pa, 4.0), AMBER, 1.45)
            else:
                self.line(x, y, *point(pa, 4.35), TEAL, 1.2, True)
        self.dot(x, y, NAVY, 4.3)
        self.text(x + 8, y + 4, "J1726", 8.4, "Bold", NAVY)
        self.line(L + 4, 405, L + 19, 405, AMBER, 1.3)
        self.text(L + 24, 408, "Gaia major axis", 8.4, "Sans", AMBER)
        self.line(L + 110, 405, L + 125, 405, TEAL, 1.3, True)
        self.text(L + 130, 408, "PS1 shift direction", 8.4, "Sans", TEAL)

    def long_profiles(self):
        x = L + 259
        self.label(x, 186, "02   /   Free circular fits")
        x0, x1 = x + 20, R - 4
        y0, y1 = 231, 366
        fx = lambda d: x0 + (float(d) - 300.0) / 1390.0 * (x1 - x0)
        fy = lambda s: y1 - (y1 - y0) * float(s) / 13.0
        for a in [0, 3, 6, 9, 12]:
            self.line(x0, fy(a), x1, fy(a))
            self.text(x0 - 5, fy(a) + 3, a, 8.5, "Sans", GREY, "right")
        for d in [300, 600, 900, 1200, 1500]:
            self.text(fx(d), y1 + 15, d, 8.3, "Sans", GREY, "center")
        for kind, tag, tint, dx in [
            ("quadratic", "Quadratic", AMBER, 0),
            ("linear", "Linear", TEAL, 77),
            ("difference", "Differenced", BLUE, 136),
        ]:
            self.line(x0 + dx, 205, x0 + dx + 10, 205, tint, 1.45)
            self.text(x0 + dx + 14, 208, tag, 8.35, "Sans", tint)
            pts = [
                (fx(r["day"]), fy(r["score"]))
                for r in self.read("j1726_profiles")
                if r["variant"] == kind
            ]
            for a, b in zip(pts, pts[1:]):
                self.line(*a, *b, tint, 1.35)
            self.dot(*min(pts, key=lambda a: a[1]), tint, 3.25)
        self.text(x0 - 1, 225, "Fit score", 8, "Sans", GREY)
        self.text((x0 + x1) / 2, 407, "Trial period (days)", 8.5, "Sans", GREY, "center")

    def long(self):
        self.start("Long periods", "A long wobble in a crowded field")
        self.para(
            L,
            112,
            BODY,
            "Gaia DR4 4111704752338441856, or 2MASS J17264054-2237529, shows a 4.90 mas displacement at 957 days. The quadratic fit reduces the residual RMS from 2.71 to 1.14 mas. Only 1.77 cycles are covered. Three visits contribute 55% of the improvement.",
            10.6,
            15.4,
            TEXT,
            151,
        )
        self.location()
        self.long_profiles()
        self.para(
            L,
            438,
            BODY,
            "The fitted axis lies within 1.6° of the line to a background star. Light from a neighbour could bias the position. A 267 mas Pan-STARRS1 shift between y and z points toward the bright pair instead. In the right panel, subtracting the bright pair's matched visits leaves a peak. Changing the drift model shifts the peak substantially.",
            9.8,
            14.2,
            TEXT,
            498,
        )
        self.heading(522, "A dark companion would have a binary-scale mass")
        rows = []
        for r in self.read("long_physics"):
            if (
                r["source_id"] != J17
                or r["variant"] not in ("linear", "quadratic")
                or r["bound"] != "False"
                or float(r["visit_rho"])
            ):
                continue
            rows.append(
                [
                    r["variant"].title(),
                    f'{float(r["ecc"]):.2f}',
                    f'{float(r["day"]):,.0f}',
                    f'{float(r["axis_mas"]):.2f}',
                    f'{float(r["dark_for_50_mj"]):.1f}',
                    f'{float(r["rv_kms"]):.2f}',
                ]
            )
        assert len(rows) == 4
        self.simple_table(
            537,
            [
                ("Drift", 90, "left", "Bold"),
                ("Eccentricity", 75, "right", "Sans"),
                ("Days", 59, "right", "Sans"),
                ("Axis (mas)", 82, "right", "Sans"),
                ("Jupiter masses", 102, "right", "Sans"),
                ("RV K (km/s)", BODY - 408, "right", "Sans"),
            ],
            rows,
            20,
            9.4,
        )
        self.para(
            L,
            661,
            BODY,
            "The table assumes the bright pair's orbital parallax of 22.831 mas and a host of 50 Jupiter masses. Each row refits the period. The quadratic acceleration is much too large for the wide separation alone. A linear drift gives 1,176 days for a circular orbit and 1,221 days when eccentricity is free.",
            9.8,
            14,
            TEXT,
            705,
        )
        self.box(L, 723, BODY, 55, JADE)
        self.para(
            L + 11,
            742,
            BODY - 22,
            "Resolved infrared spectra could test the temperature estimate of 1,964 ± 109 K and search for velocity changes of several km/s. Imaging at 20 mas could test for an inner binary.",
            9.5,
            14,
            TEAL,
            772,
            "Bold",
        )
        self.finish()

    def heatmap(self, periods):
        starts = 450
        sample = [
            (B16, "2M1633 B"),
            ("6450595924277607040", "SIPS J2045 bright"),
            ("1857525389328342784", "G 210-26 B"),
            ("1384769478538401280", "2M1559 B"),
            (WIDE, "2M1510 B"),
            ("824017070904063488", "G 196-3 B"),
            ("5877057330286155648", "Beta Cir B"),
        ]
        rates = {
            (r["source_id"], float(r["period_d"])): float(r["fraction"])
            for r in self.read("expanded_recovery")
            if r["scope"] == "expanded" and r["moon_mj"] == "5"
        }
        y0 = starts
        first = L + 123
        cw = (R - first) / len(periods)
        self.text(L + 4, y0 - 9, "Target", 8.5, "Bold", NAVY)
        for i, p in enumerate(periods):
            self.text(first + (i + 0.5) * cw, y0 - 9, f"{p:g} d", 8.4, "Bold", NAVY, "center", cw)
        for j, (sid, name) in enumerate(sample):
            y = y0 + 23 * j
            self.text(L + 4, y + 14.8, name, 9.5, "Sans", NAVY, maxw=114)
            self.line(L, y + 22.7, first - 4, y + 22.7, RULE, 0.45)
            for i, p in enumerate(periods):
                v = rates[sid, p]
                colour = [PALE, JADE, "#B8E4D3", "#61B9A3", "#1F7D70", "#005B51"][
                    sum(v > cut for cut in (0.0, 0.1, 0.3, 0.6, 0.9))
                ]
                xpos = first + cw * i
                self.box(xpos, y, cw - 1.25, 22, colour)
                label = "<1%" if 0 < v < 0.005 else (">99%" if 0.995 <= v < 1 else f"{v:.0%}")
                self.text(
                    xpos + cw * 0.5 - 0.6,
                    y + 14.5,
                    label,
                    9.1,
                    "Bold" if v > 0.6 else "Sans",
                    WHITE if v > 0.6 else NAVY,
                    "center",
                )

    def sensitivity(self):
        self.start("Sensitivity", "What could Gaia have recovered?")
        self.para(
            L,
            112,
            BODY,
            "We simulated circular orbits at the observed times and scan angles for 126 targets, then searched all three windows. Recoveries must pass both survey-wide 1% tests and match the injected frequency to within half a cycle over the observing span.",
            10.6,
            15.3,
            TEXT,
            156,
        )
        self.heading(178, "Correct recoveries across all eligible targets")
        periods = [30, 100, 300, 365.25, 500, 650, 800]
        guide = self.guide

        def cells(p, m):
            r = guide[p, m]
            counts = int(r["correct"])
            num = r["sources"]
            trials = int(r["trials"])
            assert int(num) * 256 == trials
            return [
                f"{counts:,} / {trials:,}",
                percent(counts / trials),
                f'{r["above_half"]} / {num}',
            ]

        rows = [[f"{p:g}"] + cells(p, 1) + cells(p, 5) for p in periods]
        self.simple_table(
            190,
            [
                ("Days", 51, "left", "Bold"),
                ("1 Jupiter mass", 98, "right", "Sans"),
                ("Rate", 59, "right", "Sans"),
                ("Hosts¹", 62, "right", "Sans"),
                ("5 Jupiter masses", 105, "right", "Sans"),
                ("Rate", 63, "right", "Sans"),
                ("Hosts¹", BODY - 438, "right", "Sans"),
            ],
            rows,
            19.1,
            9.1,
        )
        self.para(
            L,
            360,
            BODY,
            "¹ Hosts with at least 50% recovery, divided by eligible hosts. Injections use grouped noise, obey the mass limit and span at least two cycles. The search can also select longer periods.",
            8.95,
            12.7,
            GREY,
            390,
        )
        self.heading(414, "Recovery of five Jupiter masses on selected hosts")
        self.heatmap(periods)
        r = guide[800, 1]
        small = [guide[p, 0.054] for p in periods + [7]]
        count = sum(int(e["correct"]) for e in small)
        attempts = sum(int(e["trials"]) for e in small)
        self.para(
            L,
            632,
            BODY,
            f"Each cell uses 256 simulated orientations. Darker greens indicate higher recovery. At 800 days only {r['above_half']} of {r['sources']} hosts recovered one Jupiter mass in at least half the trials. Across eight periods, including 7 days, the search recovered {count:,} of {attempts:,} Neptune-mass injections.",
            9.35,
            13.4,
            TEXT,
            675,
        )
        bounds = {
            r["fit"]: r
            for r in self.read("bound_summary")
            if r["scope"] == "all"
            and r["shape"] == "any"
            and r["range"] == "span"
            and r["mass"] == "Neptune"
        }
        assert all(int(r["below"]) == int(r["n"]) for r in bounds.values())
        single, joint, diff = (
            float(bounds[k]["max_bound"]) for k in ("single", "joint", "relative")
        )
        c1, c2, c3 = (float(bounds[k]["threshold"]) for k in ("single", "joint", "relative"))
        self.box(L, 696, BODY, 83, JADE)
        self.label(L + 11, 713, "Why the search cannot establish a small moon")
        self.para(
            L + 11,
            731,
            BODY - 22,
            f"With our adopted host masses, a dark Neptune-mass object could score at most {single:.2f} on a single source, {joint:.2f} in a joint fit and {diff:.2f} in matched differences. The 13-shape tests require {c1:.2f}, {c2:.2f} and {c3:.2f}, respectively. The calculation covers any elliptical orbit up to the observed span. Smaller moons could still be present.",
            9.3,
            13.3,
            TEAL,
            773,
        )
        self.finish()

    def reliability(self):
        self.start("Robustness", "How strong is the evidence?")
        self.para(
            L,
            111,
            BODY,
            "We fitted the sky position along Gaia's scan direction. At each trial we refitted motion, parallax, a colour term and any modelled wide drift or known orbit. A higher score means a larger improvement over that baseline. Simulated searches measure how often noise alone reaches that score.",
            10.2,
            14.6,
            TEXT,
            157,
        )
        self.heading(184, "Four tests of the full survey")
        labels = {"short": "Short", "one cycle": "One cycle", "two cycles": "Two cycles"}
        summary = json.loads((self.results / "expanded_trials.json").read_text())
        assert summary["expanded_joint"]["n_sources"] == 124
        rows = []
        for file, method in [
            ("expanded", "Circular · 126"),
            ("expanded_shapes", "13 shapes · 126"),
            ("expanded_joint", "Joint circ. · 124"),
            ("joint_shapes", "Joint grid · 124"),
        ]:
            d = {r["source_id"]: r for r in self.read(file) if r["winner"] == "True"}
            for sid, label in [(WIDE, "2M1510 B"), (B16, "2M1633 B"), (J17, "J1726")]:
                r = d[sid]
                rows.append(
                    [
                        method,
                        label,
                        labels[r["window"]],
                        f'{float(r["grid_day"]):.2f}',
                        f'{float(r["axis_mas"]):.3f}' + ("*" if r["at_cap"] == "True" else ""),
                        percent(r["wild_union"]),
                        percent(r["gaussian_union"]),
                    ]
                )
        self.simple_table(
            197,
            [
                ("Test · hosts", 94, "left", "Sans"),
                ("Source", 72, "left", "Bold"),
                ("Window", 70, "left", "Sans"),
                ("Days", 57, "right", "Sans"),
                ("mas", 62, "right", "Sans"),
                ("Grouped", 76, "right", "Sans"),
                ("Gaussian", BODY - 431, "right", "Sans"),
            ],
            rows,
            14.55,
            8.6,
        )
        for k in [4, 7, 10]:
            self.line(L, 197 + k * 14.55, R, 197 + k * 14.55, TEAL, 0.85)
        self.para(
            L,
            400,
            BODY,
            "* At the mass ceiling. Each row shows the best window for that source and the false-alarm probabilities after all periods, shapes and hosts in the stated test. The grid covers 1-300 days, then two overlapping extensions requiring two cycles or one cycle. An eccentric orbit's scale is the unprojected reflex semimajor axis.",
            8.95,
            12.6,
            GREY,
            439,
        )
        self.heading(466, "What changes when a second star is fitted?")
        self.para(
            L,
            486,
            BODY,
            "In the joint fit both components share a parallax and have separate noise scales. Of 126 targets, 124 have a usable reference. No joint fit passes both noise tests at 1%, including when the trials cover only the 57 individually modelled targets in formal Gaia pairs. The J1726 fit reaches the allowed amplitude. More than one cause could produce this displacement.",
            9.65,
            13.85,
            TEXT,
            544,
        )
        self.heading(569, "Does eccentricity rescue the 82-day signal?")
        d = next(r for r in self.read("eccentric") if r["source_id"] == WIDE)
        v = [
            r
            for r in self.read("eccentric_velocities")
            if float(r["ecc"]) == float(d["ecc"])
            and r["phase"] == d["phase"]
            and r["jitter"] == "0"
            and r["time_shift"] == "0"
        ]
        assert len(v) == 2
        m = [
            float(r["joint_ratio"])
            for r in self.read("eccentric_joint")
            if r["covariance"] == "mixture"
        ]
        self.para(
            L,
            589,
            BODY,
            f"The 13 templates include eccentricities of 0, 0.3 and 0.6. For 2M1510 B the best shape has e = 0.6. Across seven benchmarks and short periods alone the probabilities are {percent(d['wild_bench'])} grouped and {percent(d['gaussian_bench'])} Gaussian. This orbit predicts a {float(v[0]['rv_span']):.2f} km/s velocity span. Each of the 13 best-fitting shapes agrees less well with Keck than a constant velocity.",
            9.65,
            13.85,
            TEXT,
            647,
        )
        self.box(L, 666, BODY, 109, JADE)
        self.label(L + 11, 685, "A joint comparison with independent velocity data")
        self.para(
            L + 11,
            705,
            BODY - 22,
            f"With correlated errors allowed, the likelihood averaged over 1-300 day eccentric orbits relative to no companion is {min(m):.2f} to {max(m):.2f} for Gaia and Keck together. The range covers four reductions and several choices of priors. A ratio near one leaves the models tied. New resolved velocities below 1 km/s precision could distinguish the 82-day period from an alternative near 160 days.",
            9.65,
            14.0,
            TEAL,
            765,
        )
        self.finish()

    def extension(self):
        self.start("Gaia pairs", "A wider search of resolved pairs")
        extra = {r["source_id"]: r for r in self.read("additional_sources")}
        ledger = [r for r in extra.values() if r["sample"] == "photometric"]
        good = [r for r in ledger if r["state"] == "search"]
        assert (len(ledger), len(good), len({r["group_id"] for r in good})) == (42, 33, 27)
        self.para(
            L,
            112,
            BODY,
            "The broader colour and brightness cuts added 42 faint candidates. Of these, 33 had usable data in 27 systems and 9 had too little coverage. Sixteen of the 33 required visits with multiple image peaks. The added sample contributes 1,350 visits.",
            10.6,
            15.4,
            TEXT,
            159,
        )
        self.heading(180, "Five close pairs with two usable time series each")
        self.para(
            L,
            198,
            BODY,
            "The first two pairs have published spectra for each component. For the three newly added pairs, the literature classification may refer to combined light. An asterisk marks a multipeak selection.",
            9.25,
            13.2,
            GREY,
            216,
        )
        pairs = [
            ("2M1520-4422", "6000386835164904192", "6000386835153463680", "L1.5", "L4.5"),
            ("2M1707-0558", "4364185165038935040", "4364185160742355200", "M9", "L3"),
            ("2M0228+2537", "103183535565881600", "103183535565881472", "L0:", ""),
            ("2M0428-2253", "4898159649876292096", "4898159654173165824", "L0.5", ""),
            ("2M1312+3937", "1523301243490108032", "1523301239193079808", "L0:", ""),
        ]
        entries = {**self.by_id, **extra}
        peaks = {r["source_id"]: r for r in self.read("expanded_formal") if r["winner"] == "True"}
        assert len(peaks) == 57
        rows = []
        for name, a, b, fa, fb in pairs:
            for label, sid, ref, classification in [(name, a, b, fa), ("", b, a, fb)]:
                r = entries[sid]
                assert r["companion_id"] == ref
                p = peaks[sid]
                rows.append(
                    [
                        label,
                        sid,
                        format(float(r["sep_arcsec"]), ".3f") if label else "",
                        classification or "-",
                        r["visits"] + ("*" if r["choice"] == "mixed" else ""),
                        format(float(p["grid_day"]), ".1f"),
                        percent(p["wild_union"]),
                        percent(p["gaussian_union"]),
                    ]
                )
        self.simple_table(
            230,
            [
                ("System", 88, "left", "Bold"),
                ("Gaia DR4 ID", 118, "left", "Code"),
                ("Arcsec", 44, "right", "Sans"),
                ("Type", 36, "left", "Sans"),
                ("Visits", 43, "right", "Sans"),
                ("Days", 52, "right", "Sans"),
                ("Grouped", 62, "right", "Sans"),
                ("Gaussian", BODY - 443, "right", "Sans"),
            ],
            rows,
            19.6,
            8.55,
        )
        for j in [3, 5, 7, 9]:
            self.line(
                L,
                230 + j * 19.6,
                R,
                230 + j * 19.6,
                TEAL if j == 5 else MUTED,
                1.0 if j == 5 else 0.65,
            )
        self.para(
            L,
            466,
            BODY,
            "The period column gives the strongest circular peak, including noise peaks. The two probabilities count all three windows and all 57 individually modelled components with a formal Gaia pair solution. A colon in a spectral type indicates uncertainty. A dash marks a component without a separate classification here.",
            9.1,
            13.1,
            GREY,
            513,
        )
        self.heading(535, "Do the close pairs change the result?")
        tests = [
            ("Circular", "expanded_formal"),
            ("Eccentric grid", "expanded_shapes_formal"),
            ("Joint circular", "expanded_joint_formal"),
            ("Joint eccentric", "joint_shapes_formal"),
        ]
        comparisons = []
        for method, stem in tests:
            items = [r for r in self.read(stem) if r["winner"] == "True"]
            strongest = max(items, key=lambda r: float(r["score"]))
            n = sum(max(float(r["wild_union"]), float(r["gaussian_union"])) < 0.01 for r in items)
            comparisons.append(
                [
                    method,
                    len(items),
                    format(float(strongest["grid_day"]), ".2f"),
                    percent(strongest["wild_union"]),
                    percent(strongest["gaussian_union"]),
                    n,
                ]
            )
        self.simple_table(
            551,
            [
                ("Search", 111, "left", "Bold"),
                ("Hosts", 52, "right", "Sans"),
                ("Top period (d)", 85, "right", "Sans"),
                ("Grouped", 80, "right", "Sans"),
                ("Gaussian", 77, "right", "Sans"),
                ("Both below 1%", BODY - 405, "right", "Sans"),
            ],
            comparisons,
            17.6,
            9.1,
        )
        self.para(
            L,
            654,
            BODY,
            "All four searches peak on 2M1633 B. None passes both tests in the final column. The 57 hosts span 44 formal pairs. Three more Gaia-resolved components have no individual mass model because of multiplicity or ambiguous assignment.",
            9.55,
            13.6,
            TEXT,
            701,
        )
        self.box(L, 718, BODY, 61, JADE)
        self.para(
            L + 10,
            737,
            BODY - 20,
            "Gaia can separate a pair without measuring reliable individual masses. Ten additional objects selected only by uncertain component masses were kept as controls. Nine had usable series. None enters the satellite trial count.",
            9.5,
            13.6,
            TEAL,
            770,
        )
        self.finish()

    def relative(self):
        self.start("Matched observations", "What moves relative to the other star?")
        self.para(
            L,
            111,
            BODY,
            "Gaia measured both components within one minute on 5,638 occasions. Subtracting the comparison star can remove a shared shift. It also adds noise. We searched these differences independently of the periods selected on each target, counting each pair once.",
            10.2,
            14.6,
            TEXT,
            157,
        )
        joint = {r["source_id"]: r for r in self.read("joint_shapes") if r["winner"] == "True"}
        diff = {r["source_id"]: r for r in self.read("relative_shapes") if r["winner"] == "True"}
        formal = [r for r in self.read("relative_shapes_formal") if r["winner"] == "True"]
        assert len(diff) == 102 and len(formal) == 39
        self.heading(183, "Which periods survive subtraction?")
        rows = []
        for sid, name in [
            (B16, "2M1633 B"),
            (WIDE, "2M1510 B"),
            ("6439125097428575360", "SCR J1845"),
            ("6450595924277607040", "SIPS J2045"),
        ]:
            a, b = joint[sid], diff[sid]
            rows.append(
                [
                    name,
                    b["matched"],
                    f'{float(a["grid_day"]):.2f}',
                    f'{float(a["joint_diff_score"]):.2f}',
                    f'{float(b["grid_day"]):.2f}' + ("*" if b["at_cap"] == "True" else ""),
                    percent(b["wild_union"]),
                    percent(b["gaussian_union"]),
                ]
            )
        self.simple_table(
            197,
            [
                ("Pair", 78, "left", "Bold"),
                ("Visits", 45, "right", "Sans"),
                ("Joint (d)", 66, "right", "Sans"),
                ("Score in diff.", 80, "right", "Sans"),
                ("New (d)", 65, "right", "Sans"),
                ("Grouped", 79, "right", "Sans"),
                ("Gaussian", BODY - 413, "right", "Sans"),
            ],
            rows,
            19,
            8.65,
        )
        self.para(
            L,
            309,
            BODY,
            "Joint is the period from a shared-parallax fit. The score uses the joint period, eccentricity and phase in the differences with the amplitude free. New is the best period in a fresh search of the differences with a mass ceiling (* if reached). The probabilities cover all 102 pairs, 13 shapes and three windows in that search.",
            9.1,
            13.0,
            GREY,
            353,
        )
        self.heading(378, "How much of a fitted signal appears in each series?")
        checks = {(r["source_id"], r["origin"], r["view"]): r for r in self.read("pair_transfer")}
        models = [
            (B16, "joint", "2M1633 B"),
            (B16, "relative", "2M1633 B"),
            (WIDE, "joint", "2M1510 B"),
            (WIDE, "relative", "2M1510 B"),
        ]
        series = [
            ("target", "Target", TEAL),
            ("reference", "Reference", AMBER),
            ("difference", "Difference", BLUE),
        ]
        x0, x1 = L + 156, R - 9
        for i, (_, title, colour) in enumerate(series):
            x = x0 + 108 * i
            self.dot(x, 397, colour, 3.6)
            self.text(x + 9, 400, title, 8.8, "Bold", colour)
        points = []
        for j, (sid, origin, name) in enumerate(models):
            peak = joint[sid] if origin == "joint" else diff[sid]
            y = 425 + j * 33
            self.text(L, y + 3, name, 9.25, "Bold", NAVY)
            self.text(
                L + 139, y + 3, f'{float(peak["grid_day"]):.2f} d', 9.25, "Sans", TEXT, "right"
            )
            for i, (key, _, colour) in enumerate(series):
                row = checks[sid, origin, key]
                points.append(
                    (y + 8 * (i - 1), float(row["response"]), float(row["response_sigma"]), colour)
                )
        low, high = -1.0, 1.5
        while min(v - s for _, v, s, _ in points) < low:
            low -= 0.5
        while max(v + s for _, v, s, _ in points) > high:
            high += 0.5
        transform = lambda v: x0 + (x1 - x0) * (v - low) / (high - low)
        for j in range(int((high - low) * 2) + 1):
            v = low + j * 0.5
            x = transform(v)
            self.line(x, 408, x, 541, GREY if v in (0.0, 1.0) else RULE, 0.7)
            self.text(x, 554, format(v, "g"), 8.4, "Sans", GREY, "center")
        for y, v, s, colour in points:
            self.line(transform(v - s), y, transform(v + s), y, colour, 1.6)
            self.dot(transform(v), y, colour, 3.0)
        self.para(
            L,
            575,
            BODY,
            "One means the full fitted displacement appears with the same sign. Zero means no response. The bars are formal one-sigma errors with the waveform fixed. For each pair the first row uses the joint orbit and the second uses the new relative orbit. The same observations appear in several rows.",
            9.25,
            13.4,
            GREY,
            623,
        )
        strong = max(formal, key=lambda r: float(r["score"]))
        both = sum(max(float(r["wild_union"]), float(r["gaussian_union"])) < 0.01 for r in formal)
        assert strong["source_id"] == B16 and both == 0
        self.box(L, 641, BODY, 136, JADE)
        self.label(L + 11, 661, "The 39 formal Gaia pairs with matched visits")
        self.para(
            L + 11,
            681,
            BODY - 22,
            f"The strongest peak is at {float(strong['grid_day']):.2f} days in 2M1633. Its grouped probability is {percent(strong['wild_union'])} and its Gaussian probability is {percent(strong['gaussian_union'])}. No formal pair passes both 1% tests. A relative signal alone cannot tell which star moved.",
            9.6,
            13.8,
            TEAL,
            720,
        )
        folds = self.read("relative_holdout")
        counts = [
            sum(r["near_full"] == "True" for r in folds if r["source_id"] == sid and int(r["fold"]))
            for sid in (B16, WIDE)
        ]
        assert counts == [1, 0]
        self.para(
            L + 11,
            734,
            BODY - 22,
            "We left out each of five time intervals in turn and searched the remaining visits over 1-300 days. Only one search recovered the 6.16-day period for 2M1633. None recovered the 109.59-day period for 2M1510.",
            9.55,
            13.8,
            TEAL,
            770,
        )
        self.finish()

    def attribution(self):
        self.start("Source identification", "Which star carries the long signal?")
        sdss = "1566378730380179712"
        names = [(sdss, "SDSS J1316+5735"), (J17, "J1726"), ("6659099681507716736", "L 347-72 B")]
        bank = {r["source_id"]: r for r in self.read("relative_shapes") if r["winner"] == "True"}
        evidence = {
            (r["source_id"], r["model"]): r
            for r in self.read("attribution")
            if r["method"] == "groups" and r["order"] == "2"
        }
        self.para(
            L,
            111,
            BODY,
            "Motion of a brighter star enters a measured difference with the opposite sign. Two long peaks pass both 1% tests across all 102 pairs. Neither system has a formal Gaia pair solution. The period for SDSS J1316+5735 reaches the full observing span.",
            10.3,
            14.7,
            TEXT,
            157,
        )
        self.heading(179, "The long peaks in the 102-pair search")
        rows = []
        for sid, name in names:
            b = bank[sid]
            rows.append(
                [
                    name,
                    b["matched"],
                    f"{float(b['grid_day']):,.1f}",
                    f"{float(b['axis_mas']):.2f}" + ("*" if b["at_cap"] == "True" else ""),
                    f"{float(evidence[sid,'null']['axis_mas']):.2f}",
                    percent(b["wild_union"]),
                    percent(b["gaussian_union"]),
                ]
            )
        self.simple_table(
            193,
            [
                ("Pair", 110, "left", "Bold"),
                ("Visits", 40, "right", "Sans"),
                ("Days", 59, "right", "Sans"),
                ("Limited", 68, "right", "Sans"),
                ("Free", 57, "right", "Sans"),
                ("Grouped", 84, "right", "Sans"),
                ("Gaussian", BODY - 418, "right", "Sans"),
            ],
            rows,
            20,
            8.75,
        )
        self.para(
            L,
            290,
            BODY,
            "Limited and free give the semimajor axes in mas at the same period, eccentricity and phase. An asterisk marks the ceiling. The probabilities count all periods, shapes and pairs for the limited search. They measure how unusual the relative motion is, regardless of its origin.",
            9.15,
            13.2,
            GREY,
            334,
        )
        self.heading(362, "Reduction in prediction error on omitted visits")
        self.dot(L + 4, 385, TEAL, 3.8)
        self.text(L + 13, 388, "Orbit on the ultracool target", 9, "Bold", TEAL)
        self.dot(L + 234, 385, AMBER, 3.8)
        self.text(L + 243, 388, "Orbit on the brighter reference", 9, "Bold", AMBER)
        left, right = L + 141, R - 115

        def plotx(v):
            return left + v * (right - left)

        for k in [0.0, 0.25, 0.5, 0.75, 1.0]:
            xx = plotx(k)
            self.line(xx, 409, xx, 510, RULE if k else MUTED, 0.75)
            self.text(xx, 405, f"{100*k:.0f}%", 8.15, "Sans", GREY, "center")
        self.text(R - 58, 405, "Target", 8.1, "Bold", TEAL, "right")
        self.text(R, 405, "Ref.", 8.1, "Bold", AMBER, "right")
        for j, (sid, name) in enumerate(names):
            y = 426 + 33 * j
            x1, x2 = (float(evidence[sid, k]["improvement"]) for k in ("target", "reference"))
            self.text(L, y + 3, name, 9.5, "Bold", NAVY)
            self.line(plotx(x1), y, plotx(x2), y, MUTED, 1.35)
            self.dot(plotx(x1), y, TEAL, 4.35)
            self.dot(plotx(x2), y, AMBER, 4.35)
            self.text(R - 58, y + 3, f"{100*x1:.1f}%", 9.35, "Bold", TEAL, "right")
            self.text(R, y + 3, f"{100*x2:.1f}%", 9.35, "Bold", AMBER, "right")
        self.para(
            L,
            528,
            BODY,
            "We omitted each observing group in turn, then searched each star separately using the remaining visits. Higher values mean smaller squared errors in the predicted difference compared with quadratic drift and any known orbit. Negative values mean worse predictions.",
            9.25,
            13.1,
            GREY,
            571,
        )
        self.box(L, 589, BODY, 95, JADE)
        self.label(L + 11, 609, "SDSS J1316+5735   /   the M3 reference dominates")
        null, ref, target = (
            float(evidence[sdss, key]["score"]) for key in ("null", "reference", "target")
        )
        self.para(
            L + 11,
            629,
            BODY - 22,
            f"The brighter star already had unusual astrometry in Gaia DR3. Removing its predicted shift reduces the score at 1,900 days from {null:.2f} to {ref:.3f}. Removing the ultracool target's predicted shift leaves {target:.2f}. The measurements strongly favour motion on the brighter source.",
            9.6,
            13.8,
            TEAL,
            675,
        )
        self.para(
            L,
            706,
            BODY,
            "For J1726 and L 347-72 B, the faint source gives the better prediction. Both free amplitudes exceed the satellite ceiling. Across longer gaps the forecasts depend strongly on the drift model for all three pairs. These tests locate the motion without establishing a unique orbit.",
            9.65,
            13.8,
            TEXT,
            751,
        )
        x = self.source(
            L,
            775,
            "M3 astrometry in the UCDC (Table 5)",
            "https://arxiv.org/pdf/2408.07024#page=13",
        )
        self.source(x, 775, "SPECULOOS target classifications", "https://arxiv.org/abs/2011.02069")
        self.finish()

    def size(self):
        self.start("Signal size", "Could a satellite fit the long motion?")
        self.para(
            L,
            111,
            BODY,
            "A larger orbit can fit the original measurements better and still predict later visits poorly. For J1726, the preferred size changes with the model for slow motion. The data do not give a secure satellite mass.",
            10.45,
            15.1,
            TEXT,
            157,
        )
        names = [
            ("1566378730380179712", "SDSS J1316+5735"),
            (J17, "J1726"),
            ("6659099681507716736", "L 347-72 B"),
        ]
        sizes = {r["source_id"]: r for r in self.read("pair_size")}
        self.heading(181, "Size at the observed period, in milliarcseconds")
        self.line(L + 1, 202, L + 23, 202, TEAL, 2.3)
        self.dot(L + 12, 202, TEAL, 4.2)
        self.text(L + 31, 205, "Free fit and range after dropping one group", 8.8, "Bold", TEAL)
        self.line(L + 265, 196, L + 265, 208, AMBER, 2.0)
        self.text(L + 274, 205, "Maximum at any host mass", 8.8, "Bold", AMBER)
        x0, x1 = L + 132, R - 102

        def px(size):
            return x0 + (x1 - x0) * (size - 2.0) / 6.0

        for i in range(2, 9):
            self.line(px(i), 230, px(i), 314, RULE, 0.6)
            self.text(px(i), 225, str(i), 8.2, "Sans", GREY, "center")
        self.text(R - 51, 225, "Fit", 8.1, "Bold", TEAL, "right")
        self.text(R, 225, "Limit", 8.1, "Bold", AMBER, "right")
        for j, (sid, name) in enumerate(names):
            v = sizes[sid]
            free, cap, lo, hi = (
                float(v[k])
                for k in ("free_mas", "envelope_mas", "deletion_min_mas", "deletion_max_mas")
            )
            y = 244 + j * 28
            self.text(L, y + 3, name, 9.45, "Bold", NAVY)
            self.line(px(lo), y, px(hi), y, TEAL, 2.3)
            self.dot(px(free), y, TEAL, 4.35)
            self.line(px(cap), y - 8, px(cap), y + 8, AMBER, 2.0)
            self.text(R - 51, y + 3, f"{free:.3f}", 9.1, "Bold", TEAL, "right")
            self.text(R, y + 3, f"{cap:.3f}", 9.1, "Bold", AMBER, "right")
        self.para(
            L,
            331,
            BODY,
            "The limit peaks at a host mass of 43.33 Jupiter masses, where a dark companion of 13 Jupiter masses reaches a mass ratio of 0.30. Each range holds the period, eccentricity and phase fixed. It measures sensitivity to removing data. The brighter star dominates SDSS J1316+5735.",
            9.2,
            13.4,
            GREY,
            374,
        )
        item = sizes[J17]
        gap = float(item["gaussian_lower_mas"]) - float(item["envelope_mas"])
        self.box(L, 389, BODY, 78, JADE)
        self.label(L + 11, 408, "J1726   /   the uncertainty matters")
        self.para(
            L + 11,
            427,
            BODY - 22,
            f"At 967 days the smallest amplitudes in the conditional 95% regions are {float(item['gaussian_lower_mas']):.3f} mas under Gaussian errors and {float(item['wild_lower_mas']):.3f} mas under grouped errors. The first clears the limit by only {gap:.3f} mas before rounding. Parallax uncertainty alone can close that gap.",
            9.3,
            13.5,
            TEAL,
            457,
        )
        self.heading(495, "How well do the models predict omitted visits of J1726?")
        summaries = {
            (r["method"], int(r["order"])): r
            for r in self.read("size_forecast")
            if r["source_id"] == J17
        }
        rows = []
        for method, label in [("groups", "One group"), ("intervals", "One of five intervals")]:
            for order, trend in [(1, "Linear"), (2, "Quadratic")]:
                d = summaries[method, order]
                vals = [float(d[k + "_loss"]) for k in ("null", "one", "envelope", "free")]
                rows.append([label, trend] + [f"{v:,.1f}" for v in vals])
        self.simple_table(
            509,
            [
                ("Omitted", 115, "left", "Bold"),
                ("Trend", 75, "left", "Sans"),
                ("No orbit", 77, "right", "Sans"),
                ("1 Jupiter", 76, "right", "Sans"),
                ("Any host", 78, "right", "Sans"),
                ("Free", BODY - 421, "right", "Sans"),
            ],
            rows,
            20,
            8.65,
        )
        self.para(
            L,
            628,
            BODY,
            "Lower totals of weighted squared error are better. Each fit searches again from 300 days to the observing span. The second model allows up to one Jupiter mass around a 50 Jupiter mass host. The third allows the maximum at any host mass. The last removes the size limit.",
            9.15,
            13.2,
            GREY,
            671,
        )
        self.para(
            L,
            702,
            BODY,
            "Allowing larger orbits helps on single groups only with linear drift. Over longer gaps the largest error comes from extrapolating the unrestricted quadratic fit to the first eight visits. The motion warrants follow-up, but neither the period nor the excess amplitude is secure.",
            9.95,
            14.45,
            TEXT,
            751,
        )
        self.text(
            L,
            777,
            "The same Gaia visits selected these systems. These prediction checks are exploratory.",
            8.65,
            "Sans",
            GREY,
            maxw=BODY,
        )
        self.finish()

    def interpretation(self):
        self.start("Interpretation", "How small a wobble could Gaia see?")
        self.para(
            L,
            111,
            BODY,
            "For a 100-day circular orbit, the table compares the expected astrometric motion with the typical uncertainty of a single visit. The last column uses all the visits together and gives an optimistic detection probability for a Neptune-mass object.",
            10.55,
            15.4,
            TEXT,
            158,
        )
        self.heading(184, "Reflex semimajor axes in microarcseconds")
        periods = [r for r in self.read("scales") if r["period_d"] == "100"]
        sizes = {(r["source_id"], r["moon_mj"]): r for r in periods}
        chosen = [
            ("6439125097428575360", "SCR J1845-6357 B"),
            ("824017070904063488", "G 196-3 B"),
            (B16, "2M1633 B"),
            ("6450595924277607040", "SIPS J2045 bright"),
            (WIDE, "2M1510 B"),
            ("5877057330286155648", "Beta Cir B"),
            ("1341903196662424320", "G 203-50 B"),
            ("1384769478538401280", "2M1559 B"),
        ]
        rows = []
        for sid, name in chosen:
            earth, nep, jup = [sizes[sid, m] for m in ("0.003146", "0.054", "1")]
            rows.append(
                [
                    name,
                    format(float(nep["host_mj"]), ".1f"),
                    format(1000.0 * float(nep["median_visit_mas"]), ",.0f"),
                    format(float(earth["axis_uas"]), ".2f"),
                    format(float(nep["axis_uas"]), ".2f"),
                    format(float(jup["axis_uas"]), ".1f"),
                    percent(nep["ideal_max_power"]),
                ]
            )
        self.simple_table(
            201,
            [
                ("Target", 120, "left", "Bold"),
                ("Host¹", 53, "right", "Sans"),
                ("Visit error", 70, "right", "Sans"),
                ("Earth", 53, "right", "Sans"),
                ("Neptune", 67, "right", "Sans"),
                ("Jupiter", 65, "right", "Sans"),
                ("Power", BODY - 428, "right", "Sans"),
            ],
            rows,
            19.3,
            9.1,
            emphasis={5},
        )
        self.para(
            L,
            393,
            BODY,
            "¹ Adopted host mass in Jupiter masses. The Earth, Neptune and Jupiter columns use those masses for a dark secondary. Some host masses are illustrative. The visit error includes the 200 microarcsecond floor.",
            9.15,
            13.1,
            GREY,
            425,
        )
        best = max(float(r["ideal_max_power"]) for r in periods if r["moon_mj"] == "0.054")
        self.box(L, 443, BODY, 78, JADE)
        self.label(L + 11, 461, "Even with the orbit known in advance")
        self.para(
            L + 11,
            479,
            BODY - 22,
            f"At 100 days the most favourable Neptune-mass signal among 126 targets would pass a 1% test only {percent(best)} of the time. This assumes the best phase and orientation, independent Gaussian visit errors, a known waveform and the adopted baseline. Noise alone passes 1% of the time.",
            9.5,
            13.9,
            TEAL,
            511,
        )
        self.heading(550, "Can the short-period fits predict unseen Gaia visits?")
        check = {r["source_id"]: r for r in self.read("forecast") if r["noise"] == "correlated"}
        first, second = check[WIDE], check[B16]
        self.para(
            L,
            570,
            BODY,
            f"We divided the visits into five time intervals. Searching the other four from scratch across all 13 shapes reduced total withheld squared error by {percent(first['improvement'])} for 2M1510 B. Four training sets selected about 82 days and the fifth selected 163 days. For 2M1633 B the error rose by {percent(-float(second['improvement']))}.",
            9.7,
            14.0,
            TEXT,
            617,
        )
        self.para(
            L,
            638,
            BODY,
            f"In simulations allowing shared errors, {percent(first['benchmark_tail'])} produced an improvement at least as large as 2M1510 B somewhere among the seven benchmarks. The folds share data. All five nominal fits agree less well with the independent Keck measurements than a constant velocity.",
            9.7,
            14.0,
            TEXT,
            682,
        )
        self.line(L, 695, R, 695)
        self.label(L, 715, "Data and selected references   /   links")
        x = L
        for title, link in [
            (
                "ESA Gaia DR4 epochs",
                "https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html",
            ),
            ("UCDC", "https://arxiv.org/abs/2408.07024"),
            ("UltracoolSheet", "https://zenodo.org/records/15802304"),
            ("2M1510 velocities", "https://arxiv.org/pdf/2001.07175#page=33"),
            ("G 196-3 B", "https://arxiv.org/pdf/1406.1345#page=14"),
        ]:
            x = self.source(x, 735, title, link)
        x = L
        for title, link in [
            ("SCR J1845", "https://arxiv.org/abs/0706.3824"),
            ("2M1520", "https://arxiv.org/abs/astro-ph/0611697"),
            ("2M1707", "https://arxiv.org/abs/astro-ph/0608143"),
            ("SIPS J2045", "https://arxiv.org/abs/2611.21986"),
            ("Pair masses", "https://arxiv.org/pdf/2612.03650"),
        ]:
            x = self.source(x, 753, title, link)
        self.text(
            L,
            777,
            "Gaia data processed by DPAC. Full credits, archive queries and numerical checks accompany the report.",
            8.65,
            "Sans",
            GREY,
            maxw=BODY,
        )
        self.finish()

    def write(self):
        for page in (
            self.cover,
            self.census,
            self.short,
            self.long,
            self.sensitivity,
            self.reliability,
            self.extension,
            self.relative,
            self.attribution,
            self.size,
            self.interpretation,
        ):
            page()
        if self.warnings:
            raise ValueError(f"Layout warnings {self.warnings}")
        self.c.save()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=ROOT / "results")
    p.add_argument("--out", type=Path, default=ROOT / "output/pdf/gaia-companion-search.pdf")
    args = p.parse_args()
    Brief(args.results, args.out).write()
    print("Saved", args.out)


if __name__ == "__main__":
    main()
