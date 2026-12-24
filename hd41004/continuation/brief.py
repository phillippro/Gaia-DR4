"""Create the two-page, print-friendly observing brief from verified products."""
import argparse
import csv
from datetime import date
import json
from math import sqrt
from pathlib import Path

import matplotlib
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

INK, TEAL, BLUE, RED, MUTED, LINE, PALE = (
    "#142F45",
    "#007767",
    "#215C95",
    "#AC4527",
    "#495F71",
    "#D4DFE5",
    "#EFF5F7",
)
W, H = A4
L, R = 39, W - 39


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fonts():
    folder = Path(matplotlib.get_data_path()) / "fonts/ttf"
    for face, source in [
        ("Text", "DejaVuSans"),
        ("Bold", "DejaVuSans-Bold"),
        ("Serif", "DejaVuSerif"),
    ]:
        pdfmetrics.registerFont(TTFont(face, str(folder / (source + ".ttf"))))


def text(c, x, y, s, size=10, face="Text", color=INK, align="left"):
    w = pdfmetrics.stringWidth(s, face, size)
    if align == "right":
        x -= w
    elif align == "center":
        x -= w / 2
    if x < 15 or x + w > W - 15:
        raise ValueError("Line exceeds page margin: " + s)
    c.setFillColor(HexColor(color))
    c.setFont(face, size)
    c.drawString(x, H - y, s)
    return w


def line(c, x1, y1, x2, y2, color=LINE, width=0.65):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x1, H - y1, x2, H - y2)


def rect(c, x, y, w, h, color=PALE):
    c.setFillColor(HexColor(color))
    c.rect(x, H - y - h, w, h, fill=1, stroke=0)


def paragraph(c, x, y, s, width=R - L, size=10.4, leading=15, color=INK):
    for t in simpleSplit(s, "Text", size, width):
        text(c, x, y, t, size, "Text", color)
        y += leading
    return y


def header(c, n, section, title, summary):
    rect(c, L, 30, 15, 4, TEAL)
    text(c, L + 23, 36, "HD 41004    /    " + section, 8.5, "Bold", TEAL)
    text(c, R, 36, "23 DECEMBER 2026", 8.3, "Bold", MUTED, "right")
    line(c, L, 48, R, 48)
    text(c, L, 83, title, 24, "Serif")
    paragraph(c, L, 109, summary, size=11, leading=16, color=MUTED)
    line(c, L, 795, R, 795)
    text(
        c, L, 815, "HD 41004    /    HIP 28393    /    Gaia 4794830231453653888", 8.1, "Text", MUTED
    )
    text(c, R, 815, f"{n}   /   2", 8.3, "Bold", TEAL, "right")


def links(c, pairs):
    x = L
    for label, url in pairs:
        size = text(c, x, 778, label, 8.15, "Bold", BLUE)
        c.linkURL(url, (x, H - 781, x + size, H - 768), relative=0, thickness=0)
        x += size + 20


def evidence(c, out):
    meta = json.loads((out / "hgca.json").read_text())
    quality = json.loads((out / "gaia_quality.json").read_text())
    obs = meta["observed_east_north_masyr"][0]
    sigma = sqrt(meta["covariance"][0][0])
    bias = [
        r
        for r in read(out / "hgca_blend.tsv")
        if r["orbit"] == "scan_primary_fixed" and r["model"] == "single" and r["psf"] == "matched"
    ]
    other = next(
        r
        for r in read(out / "gaia_sampling.tsv")
        if r["orbit"] == "scan_primary_fixed"
        and r["scan_set"] == "alternate"
        and float(r["B_over_A"]) == 0.05625
    )
    header(
        c,
        1,
        "ASTROMETRY",
        "Calibrate the blended images first",
        "Gaia measures a change in apparent motion. Light from the secondary can shift a fitted centroid in the same direction. The present data leave the mass of HD 41004 Ab uncertain.",
    )
    rect(c, L, 157, R - L, 77)
    line(c, 295, 170, 295, 220, "#CBD9DE")
    text(c, L + 12, 177, "OBSERVED   /   EAST COMPONENT", 8, "Bold", TEAL)
    text(c, L + 12, 202, f"{obs:.3f} ± {sigma:.3f} mas/yr", 15, "Bold")
    text(c, L + 12, 220, "Gaia EDR3 minus the long-term motion", 8.6, "Text", MUTED)
    text(c, 308, 177, "SIMULATED   /   EASTWARD BIAS", 8, "Bold", RED)
    text(c, 308, 202, f'{float(bias[1]["delta_east_masyr"]):.3f} mas/yr', 15, "Bold")
    text(c, 308, 220, "One-source fit at a 5.625% light ratio", 8.6, "Text", MUTED)
    text(c, L, 265, "How much can a one-source fit shift the result?", 13.3, "Bold")
    text(c, L, 286, "B/A light ratio", 8.6, "Bold", MUTED)
    text(c, 140, 286, "Simulated bias in the east component (mas/yr)", 8.6, "Bold", MUTED)
    text(c, R, 286, "All 40 visits", 8.6, "Bold", MUTED, "right")
    x = lambda k: 140 + (1.0 + k) * 318.0
    for k in [-1.0, -0.75, -0.5, -0.25, 0.0]:
        line(c, x(k), 296, x(k), 387, LINE if k else MUTED)
        text(c, x(k), 401, f"{k:.2f}" if k else "0", 8.4, "Text", MUTED, "center")
    for j, r in enumerate(bias):
        y = 311 + j * 31
        val = float(r["delta_east_masyr"])
        lo, hi = [float(r["thin_east_p" + k]) for k in ["10", "90"]]
        text(c, L, y + 3, ["3.50%", "5.625%", "7.50%"][j], 10, "Bold")
        line(c, x(lo), y, x(hi), y, RED, 1.8)
        for a in [lo, hi]:
            line(c, x(a), y - 4, x(a), y + 4, RED, 1.4)
        c.setFillColor(HexColor(RED))
        c.circle(x(val), H - y, 4.1, stroke=0, fill=1)
        text(c, R, y + 3, f"{val:.3f}", 10, "Bold", RED, "right")
    bottom = paragraph(
        c,
        L,
        425,
        "Dots show median shifts across 12 pixel placements for the 963-day example. Lines span the middle 80%% after omitting 8 of 40 forecast visits. With all 99 visits from a second forecast, the 5.625%% example shifts by %.3f mas/yr. Neither forecast gives the accepted transit list."
        % float(other["delta_east_masyr"]),
        size=9.3,
        leading=13.8,
        color=MUTED,
    )
    if bottom > 485:
        raise ValueError("Figure caption does not fit")
    line(c, L, 482, R, 482)
    text(c, L, 507, "Three checks before interpreting the orbit", 13.2, "Bold")
    note = [
        (
            "Recover the Gaia windows.",
            f'The DR3 single-source fit has a high RUWE of {quality["dr3_ruwe"]:.2f}. Match accepted CCDs and transits. Calibrate both stars against independent controls and test the correction on held-out transit groups.',
        ),
        (
            "Check the 2014 separation.",
            "The measured separation was 292.9 mas. Interpolating the 2013 and 2015 sky positions gives 302.9 mas. Inspect the imaging run, detector and quadrant before changing its weight.",
        ),
        (
            "Test the dynamics of each candidate.",
            "Separate fits to 117 Hipparcos scans and to catalogue motion hit limits near 1,062 and 1,484 days. In a different fit at 1,449 days, the wide pair becomes unbound in a three-body simulation. Keep competing periods in the analysis.",
        ),
    ]
    for j, (title, body) in enumerate(note):
        y = 534 + 74 * j
        text(c, L, y, f"0{j+1}", 10, "Bold", TEAL)
        text(c, L + 29, y, title, 10.2, "Bold")
        if paragraph(c, L + 29, y + 16, body, R - L - 29, 9.65, 13.9, MUTED) > y + 64:
            raise ValueError("Check text overflow")
    text(
        c,
        L,
        754,
        "Data include ESA Gaia / DPAC observations. Image shifts are simulations. No DR4 windows were used.",
        8.6,
        "Text",
        MUTED,
    )
    links(
        c,
        [
            ("HGCA catalogue", "https://doi.org/10.3847/1538-4365/abf93c"),
            ("SOAR calibration", "https://arxiv.org/pdf/2605.01487#page=4"),
            ("Gaia forecasts", "https://gaia.esac.esa.int/gost/"),
            ("Original project", "https://github.com/phillippro/Gaia-DR4/tree/main/hd41004"),
        ],
    )
    c.showPage()


def scheduling(c, out):
    data = read(out / "period_confusion.tsv")
    stress = read(out / "cadence_stress.tsv")

    def accuracy(scenario, program, order):
        row = next(
            r
            for r in (data if scenario == "reference" else stress)
            if r["program"] == program
            and int(r["degree"]) == order
            and r.get("scenario", "reference") == scenario
        )
        return float(row["balanced"])

    def central_precision(name):
        rows = [r for r in data if r["program"] == name and int(r["degree"]) == 1]
        counts = {int(r["true_band"]): float(r["assigned_2"]) * int(r["mc_per_band"]) for r in rows}
        return counts[2] / sum(counts.values())

    programs = read(out / "cadence.tsv")
    dates = next(r["dates_utc"].split() for r in programs if r["program"] == "extended6")
    windows = {r["date_utc"]: r for r in read(out / "cadence_visibility.tsv")}
    header(
        c,
        2,
        "OBSERVING PLAN",
        "Spread six visits over six seasons",
        "Check for recent spectra first. The simulations favor a longer baseline. Measure both components together and maintain a common velocity scale.",
    )
    text(c, L, 168, "How often did the simulations recover the right period group?", 12.3, "Bold")
    for i, (label, color) in enumerate(
        [("Through March 2029", BLUE), ("Through March 2032", TEAL)]
    ):
        x = L + 169 * i
        rect(c, x, 185, 11, 8, color)
        text(c, x + 17, 193, label, 9.2, "Bold", color)
    x0 = 234
    for j, (label, subtitle, tag, k) in enumerate(
        [
            ("10 m/s, linear drift", "Reference case", "reference", 1),
            ("20 m/s, quadratic drift", "Larger noise and extra curvature", "reference", 2),
            ("Unknown orbital phase", "10 m/s, linear drift", "phase", 1),
        ]
    ):
        y = 214 + 48 * j
        text(c, L, y + 10, label, 9.8, "Bold")
        text(c, L, y + 25, subtitle, 8.45, "Text", MUTED)
        for i, (name, color) in enumerate([("compact6", BLUE), ("extended6", TEAL)]):
            val = accuracy(tag, name, k)
            length = val * 338
            rect(c, x0, y + 15 * i, length, 10, color)
            text(c, x0 + length + 6, y + 9 + 15 * i, f"{val:.0%}", 9.4, "Bold", color)
    paragraph(
        c,
        L,
        363,
        "Each of four period groups contributes 2,048 signals. Chance accuracy is 25%. In the reference case, "
        f"when the model chose 925–1,001 days, it was correct {central_precision('compact6'):.0%} of the time "
        f"through 2029 and {central_precision('extended6'):.0%} through 2032. These figures measure period classification only.",
        size=9.3,
        leading=13.6,
        color=MUTED,
    )
    line(c, L, 409, R, 409)
    text(c, L, 435, "Illustrative La Silla windows", 13.2, "Bold")
    text(c, R, 434, "UTC    /    NO TIME RESERVED", 8.1, "Bold", TEAL, "right")
    fields = [L + 9, 188, 337, R - 9]
    for i, label in enumerate(["Date", "Dark window", "Example time", "Elevation"]):
        text(c, fields[i], 458, label, 8.8, "Bold", MUTED, "right" if i == 3 else "left")
    for i, t in enumerate(dates):
        row = windows[t]
        y = 481 + 22.7 * i
        if not i % 2:
            rect(c, L, y - 15, R - L, 22.7)
        values = [
            date.fromisoformat(t).strftime("%d %b %Y"),
            row["start_utc"] + " - " + row["end_utc"],
            row["example_utc"],
            f'{float(row["alt_deg"]):.0f}°',
        ]
        for j, value in enumerate(values):
            text(
                c,
                fields[j],
                y,
                value,
                9.6,
                "Bold" if j == 0 else "Text",
                INK,
                "right" if j == 3 else "left",
            )
    line(c, L, 604, R, 604)
    paragraph(
        c,
        L,
        625,
        "Elevation is for the example time. Windows allow at least two hours above 45° with the Sun below −18°. Check Moon, weather and overheads. Revisit the February 2031 date after new velocities arrive. One highly eccentric orbit puts it within days of periastron.",
        size=9.35,
        leading=13.8,
        color=MUTED,
    )
    text(c, L, 690, "Archive work can reduce the need for new visits", 12, "Bold")
    paragraph(
        c,
        L,
        711,
        "Check for later CORALIE spectra and retrieve the original two-component table. The local series contains 149 primary and 103 secondary velocities. Verify the 46 remaining epochs and any hardware changes before pooling measurements.",
        size=9.7,
        leading=14.1,
    )
    links(
        c,
        [
            ("Zucker et al. 2004", "https://doi.org/10.1051/0004-6361:20040384"),
            ("VizieR table", "https://doi.org/10.26093/cds/vizier.34260695"),
            ("NASA archive", "https://exoplanetarchive.ipac.caltech.edu/overview/HD%2041004%20B"),
            ("La Silla site", "https://cdn3.eso.org/sci/facilities/lasilla/site/aboutls.html"),
        ],
    )
    c.showPage()


def run(out, dest):
    fonts()
    dest.parent.mkdir(parents=True, exist_ok=True)
    pdf = Canvas(str(dest), pagesize=A4, invariant=1, pageCompression=1)
    pdf.setTitle("HD 41004 | Astrometry and a six-season observing plan")
    pdf.setAuthor("HD 41004 project")
    evidence(pdf, out)
    scheduling(pdf, out)
    pdf.save()


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--pdf", type=Path, default=Path("output/pdf/HD41004_followup.pdf"))
    args = cli.parse_args()
    run(args.out, args.pdf)
