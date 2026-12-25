"""One-page sheet for the HD 4113 HARPS observing discussion."""
from pathlib import Path
import csv
import json
from datetime import datetime, timedelta
import matplotlib
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.lib.utils import simpleSplit

ROOT = Path(__file__).resolve().parent
fn = ROOT / "HD4113_HARPS_forecast.pdf"
for f, d in [("B", "DejaVuSans-Bold"), ("D", "DejaVuSans"), ("T", "DejaVuSerif-Bold")]:
    pdfmetrics.registerFont(
        TTFont(f, str(Path(matplotlib.get_data_path()) / "fonts/ttf" / (d + ".ttf")))
    )
W, H = 612, 792
C = canvas.Canvas(str(fn), pagesize=(W, H), invariant=1, pageCompression=1)
C.setTitle("HD 4113 | Testing the September 2027 periastron with HARPS")
C.setAuthor("HD 4113 student investigation")
ink = "#172f40"
grey = "#405d6c"
teal = "#00695e"
orange = "#aa491f"
pale = "#e9f5f1"
slate = "#EDF3F6"
border = "#cfdee4"
white = "#ffffff"
blue = "#434f8a"


def line(x, y, z, w, co=border, lw=0.65):
    C.setLineWidth(lw)
    C.setStrokeColor(HexColor(co))
    C.line(x, H - y, z, H - w)


def rect(x, y, w, h, co):
    C.setFillColor(HexColor(co))
    C.rect(x, H - y - h, w, h, fill=1, stroke=0)


def text(x, y, s, sz=10, face="D", co=ink, anchor="left", limit=None):
    width = pdfmetrics.stringWidth(s, face, sz)
    if limit is not None:
        assert width <= limit, (s, width, limit)
    assert x - width * (1 if anchor == "right" else 0.5 if anchor == "center" else 0) > 15, (s, x)
    assert x + width * (0 if anchor == "right" else 0.5 if anchor == "center" else 1) < W - 15, (
        s,
        x,
        width,
    )
    C.setFillColor(HexColor(co))
    C.setFont(face, sz)
    {"left": C.drawString, "center": C.drawCentredString, "right": C.drawRightString}[anchor](
        x, H - y, s
    )


def para(x, y, s, w, sz=10, lead=14, color=ink, n=4):
    lines = simpleSplit(s, "D", sz, w)
    assert len(lines) <= n, (len(lines), s)
    for j, a in enumerate(lines):
        text(x, y + j * lead, a, sz, "D", color)


def link(x, y, s, url):
    text(x, y, s, 8, "B", teal)
    w = pdfmetrics.stringWidth(s, "B", 8)
    line(x, y + 2, x + w, y + 2, teal, 0.4)
    C.linkURL(url, (x, H - y - 3, x + w, H - y + 9), relative=0, thickness=0)


def read(f):
    return json.loads((ROOT / f).read_text())


def rows(f):
    with (ROOT / f).open(newline="") as stream:
        return list(csv.DictReader(stream))


ep = read("ephemeris.json")["H"]
sim = read("simulations.json")
astro = read("sky_comparison.json")
curves = rows("curve.csv")
recommended = rows("harps_2027.csv")
values = [
    ep["T_std_h"],
    sim["two_flanks"]["H"]["T_hr"]["expected_posterior_rms"],
    sim["preferred4"]["H"]["T_hr"]["expected_posterior_rms"],
]
rvs = 100 * sim["preferred4"]["equal_weight_HL_accuracy"]
sky = 100 * astro["equal_weight_accuracy"]
text(42, 32, "HD 4113    /    OBSERVING FORECAST", 9, "B", teal)
text(570, 32, "LA SILLA    /    HARPS    /    2027", 8.5, "B", grey, "right")
line(42, 43, 570, 43, teal, 1.3)
text(42, 75, "Timing the orbit of HD 4113 b", 23.6, "T")
para(
    42,
    97,
    "Four stellar radial velocities (RVs) near periastron could halve the uncertainty in its timing. A new relative position of C would give a much stronger test of the direction of its sky motion.",
    528,
    10.8,
    14,
    grey,
    2,
)
text(42, 142, "Where to place the observations", 13.6, "T")
text(570, 142, "ALL DATES UTC", 8, "B", grey, "right")
text(
    42, 161, "Predicted change in stellar RV since 27 September at 05:00 UTC (m/s)", 9.4, "D", grey
)
X = lambda u: 76 + 480 * (u - 1) / 10
Y = lambda v: 338 - 141 * (v + 60) / 140
xx = [float(c["days_since_Sep24_05UTC"]) for c in curves]
ii = [i for i, day in enumerate(xx) if 1 <= day <= 11]
for y in [-60, -30, 0, 30, 60]:
    line(76, Y(y), 556, Y(y), "#8fa7b3" if y == 0 else border, 0.95 if y == 0 else 0.45)
    text(67, Y(y) + 3, str(y), 8.6, "D", grey, "right")
for i in range(1, 12):
    stamp = datetime(2027, 9, 24) + timedelta(days=i)
    text(X(i), 352, stamp.strftime("%d %b").lstrip("0"), 8.5, "D", grey, "center")
    line(X(i), 337, X(i), 340, grey, 0.65)


def path(points, stroke, fill=None, lw=1.8):
    p = C.beginPath()
    for j, (a, b) in enumerate(points):
        (p.moveTo if j == 0 else p.lineTo)(a, H - b)
    if fill:
        C.setFillColor(HexColor(fill))
        p.close()
    C.setStrokeColor(HexColor(stroke))
    C.setLineWidth(lw)
    C.drawPath(p, fill=bool(fill), stroke=not bool(fill))


coords = lambda tag: [(X(xx[j]), Y(float(curves[j]["H_" + tag]))) for j in ii]
path(coords("p16") + coords("p84")[::-1], teal, "#bde4dc")
xpass = (
    datetime.fromisoformat(ep["T_UTC"][2]) - datetime(2027, 9, 24, 5)
).total_seconds() / 86400.0
xpeak = (
    datetime.fromisoformat(ep["b_peak_UTC"][2]) - datetime(2027, 9, 24, 5)
).total_seconds() / 86400.0
for xxv, name, col in [(xpass, "Periastron", blue), (xpeak, "RV maximum", grey)]:
    C.setDash(3, 3)
    line(X(xxv), 188, X(xxv), 338, col, 0.85)
    C.setDash()
    text(X(xxv), 182, name, 8.6, "B", col, "center")
path(coords("p50"), teal, lw=2)
for row in recommended:
    i = (datetime.fromisoformat(row["utc"]) - datetime(2027, 9, 24, 5)).days
    C.setFillColor(HexColor(orange))
    C.setStrokeColor(HexColor(white))
    C.setLineWidth(1.1)
    C.circle(X(i), H - Y(float(row["H_delta_rv_mps_p50"])), 4.25, stroke=1, fill=1)
line(43, 374, 60, 374, teal, 1.8)
text(66, 377, "Median prediction", 8.5, "D", grey)
rect(179, 370, 14, 8, "#bde4dc")
text(199, 377, "Central 68% of orbits", 8.5, "D", grey)
C.setFillColor(HexColor(orange))
C.circle(340, H - 374, 3.3, stroke=0, fill=1)
text(349, 377, "Suggested visit", 8.5, "D", grey)
text(570, 377, "Fit H", 8.5, "B", teal, "right")
text(42, 405, "Four visits at 05:00 UTC", 13.5, "T")
text(570, 405, "PERIASTRON NEAR 28 SEP, 05:40 UTC", 8.0, "B", blue, "right")
rect(42, 416, 528, 21, ink)
for x, lab, a in [
    (53, "UTC DATE", "left"),
    (181, "CHILEAN EVENING", "center"),
    (342, "RV CHANGE (m/s)", "right"),
    (554, "CENTRAL 68% RANGE (m/s)", "right"),
]:
    text(x, 430, lab, 8.15, "B", white, a)
for j, row in enumerate(recommended):
    yy = 437 + 20 * j
    if j % 2:
        rect(42, yy, 528, 20, slate)
    val = lambda k: float(row["H_delta_rv_mps_" + k])
    text(
        53,
        yy + 13.5,
        datetime.fromisoformat(row["utc"]).strftime("%d %b").lstrip("0"),
        9.6,
        "B",
        ink,
    )
    text(
        181,
        yy + 13.5,
        datetime.fromisoformat(row["local_evening"]).strftime("%d %b").lstrip("0"),
        9.6,
        "D",
        ink,
        "center",
    )
    text(342, yy + 13.5, f"{val('p50'):+.1f}" if j else "0.0", 9.6, "B", teal, "right")
    text(
        554,
        yy + 13.5,
        (f"{val('p16'):+.1f} to {val('p84'):+.1f}" if j else "Reference visit"),
        9.4,
        "D",
        grey,
        "right",
    )
line(42, 517, 570, 517)
para(
    42,
    533,
    "If only two visits are available, prioritize 27 September and 2 October. The chart and table show the orbital signal before measurement noise. The predicted RV maximum follows periastron by about two days.",
    528,
    9.1,
    12,
    grey,
    2,
)
rect(42, 560, 528, 61, pale)
text(54, 577, "EXPECTED UNCERTAINTY IN PERIASTRON TIME", 8.1, "B", teal)
for j, (lab, sd) in enumerate(zip(["Current fit", "Two visits", "Four visits"], values)):
    x = 54 + 176 * j
    if j:
        line(x - 12, 586, x - 12, 612, "#afcdc5", 0.6)
    text(x, 604, lab, 9.3, "D", ink)
    text(x + 145, 605, f"{sd:.1f} h", 14, "B", teal, "right")
text(42, 646, "What these measurements can resolve", 13, "T")
para(
    42,
    664,
    f"With equal starting odds, four RVs distinguish the two SPHERE orbit fits in {rvs:.1f}% of simulated cases. One relative position on 15 August 2027 with 2 mas uncertainty per coordinate gives about {sky:.0f}%. RVs from one periastron passage cannot establish Kozai-Lidov cycling or the initial eccentricity of b.",
    528,
    9.8,
    13,
    ink,
    3,
)
line(42, 703, 570, 703)
para(
    42,
    718,
    "Forecast from 19,200 joint draws per fit using 459 public RVs and astrometry. Fit H uses remeasured H2 positions. Fit L uses the published pair. The timing model uses two Keplerian orbits, one free HARPS offset, 2 m/s independent noise per night and a 2 m/s correlated term with a five-day decay time. The dates are illustrative and require approved observing time.",
    528,
    8.35,
    11,
    grey,
    3,
)
link(
    42,
    763,
    "HARPS 2026 upgrade",
    "https://www.eso.org/sci/facilities/lasilla/instruments/harps/news/harps_upgrade_2026.html",
)
link(166, 763, "ESO P118 call", "https://www.eso.org/sci/observing/phase1/p118/CfP118.pdf")
link(
    257, 763, "Public orbit fits", "https://github.com/phillippro/Gaia-DR4/tree/main/hd4113/student"
)
text(570, 763, "25 DEC 2026    /    WORKING NOTE", 7.9, "B", grey, "right")
C.showPage()
C.save()
import fitz

dest = ROOT.parent / "work/harps"
dest.mkdir(parents=True, exist_ok=True)
with fitz.open(fn) as doc:
    assert len(doc) == 1 and len(doc[0].get_links()) == 3
    for x, y, z, w, txt, *_ in doc[0].get_text("blocks"):
        assert x > 10 and z < W - 10 and y >= 10 and w < H - 10, (x, z, txt[:30])
    doc[0].get_pixmap(dpi=115, alpha=False).save(str(dest / "note.png"))
print(fn)
