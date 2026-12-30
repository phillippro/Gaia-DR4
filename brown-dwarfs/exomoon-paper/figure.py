"""Draw the two diagnostics from the parent survey, without fitting any orbits."""
from pathlib import Path
import argparse
import csv
import math

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "evidence-survey"
PDF = HERE / "output" / "pdf" / "diagnostics.pdf"
PREVIEW = HERE / "diagnostics.png"


def rows(path):
    with (STUDY / path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def one(table, **criteria):
    matches = [row for row in table if all(row[key] == value for key, value in criteria.items())]
    if len(matches) != 1:
        raise ValueError(f"Expected one row for {criteria}, found {len(matches)}")
    return matches[0]


def require(actual, expected, name):
    if actual != expected:
        raise ValueError(f"{name} changed from {expected} to {actual}. Review the text and figure.")


def measurements():
    sample = rows("results/overview.csv")
    totals = (len({r["id"] for r in sample}),
              sum(int(r["Gaia_A"]) > 0 and int(r["Gaia_B"]) > 0 for r in sample),
              sum(int(r["Gaia_A"]) + int(r["Gaia_B"]) for r in sample),
              sum(int(r["scientific_rank"]) for r in sample))
    require(totals, (89, 69, 11593, 86), "Systems, paired tracks, transits, ranked systems")
    star = rows("provenance/gaia/206893_qc.csv")
    require(len({r["transit_id"] for r in star}), 56, "HD 206893 A transits")
    hd = one(sample, id="206893")
    transfer = one(rows("results/matched_attribution.csv"), key="archive206",
                   case="adapt", hd="206893", tag="ident", interval="full", window="common")
    require((round(float(transfer["geometric_BA"]), 2), round(float(hd["B0"]), 3),
             round(float(hd["AB_A"]), 3)), (2.24, 0.962, 0.991), "HD 206893 model comparisons")

    limits = rows("results/host_continuous.csv")
    def endpoint(case, period):
        return float(one(limits, hd="206893", period=period, case=case)["upper"])

    mass = [endpoint(case, "600.0") for case in ("replacement", "night", "noGaia")]
    require([round(x, 2) for x in mass], [0.80, 1.27, 1.66], "600-day upper endpoints")
    require(round(endpoint("replacement", "277.59"), 2), 1.46, "Candidate-period endpoint")

    nights = rows("results/cd_doppler_nights.csv")
    require((len(nights), len({r["date"] for r in nights})), (22, 22), "CD spectra by night")
    models = rows("results/cd_doppler.csv")
    pairs = [("vel", "standard"), ("extX", "ext_wide"), ("joint", "d50_s075")]
    factors = [float(one(models, case=c, profile=p)["mixed"]) for c, p in pairs]
    require([f"{v:.{i}f}" for i, v in enumerate(factors, 1)],
            ["75.9", "4.68", "0.040"], "Satellite Bayes factors")

    pilot = rows("population/input/sample.csv")
    require((len(pilot), sum(int(r["reference"]) for r in pilot)), (59, 22), "Pilot samples")
    analog = one(rows("population/results/benchmark.csv"), law="analog")
    require((int(analog["n"]), round(100 * float(analog["upper95"]), 1)),
            (22, 94.1), "Occurrence upper percentile")
    return mass, factors


def draw(mass, factors):
    import reportlab
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfgen import canvas

    for face in ("Vera", "VeraBd"):
        file = Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")
        pdfmetrics.registerFont(TTFont(face, str(file)))
    PDF.parent.mkdir(exist_ok=True, parents=True)
    # At 178 mm wide, labels retain their intended two-column size.
    page = canvas.Canvas(str(PDF), pagesize=(505, 320), invariant=1, initialFontName="Vera")
    page.setTitle("Stellar astrometry and spectral line shapes in exomoon tests")
    page.setAuthor("")
    ink, dim, grid = "#132D40", "#435A6A", "#D5DFE4"
    teal, orange = "#006C73", "#AB430C"
    left, right = 152, 447

    def label(x, y, s, size=9.0, color=ink, bold=False, align="left"):
        page.setFillColor(color)
        page.setFont("VeraBd" if bold else "Vera", size)
        method = {"left": page.drawString, "right": page.drawRightString,
                  "center": page.drawCentredString}[align]
        method(x, y, s)

    def line(x1, y1, x2, y2, color=grid, width=0.6):
        page.setLineWidth(width)
        page.setStrokeColor(color)
        page.line(x1, y1, x2, y2)

    def panel(y, title, subtitle, axis, categories, values, ticks, log=False):
        color = orange if log else teal
        label(9, y, title, 11.6, bold=True)
        label(9, y-15, subtitle, 8.6, dim)
        transform = math.log10 if log else float
        lower, upper = transform(ticks[0]), transform(ticks[-1])

        def location(value):
            v = transform(value)
            if not lower <= v <= upper:
                raise ValueError("Point outside the plot")
            return left + (right-left) * (v-lower) / (upper-lower)

        for tick in ticks:
            x = location(tick)
            ref = log and tick == 1
            if ref:
                page.setDash(2.5, 2)
            line(x, y-26, x, y-102, dim if ref else grid, 0.85 if ref else 0.55)
            page.setDash()
            label(x, y-114, f"{tick:g}", 8.3, ink if ref else dim, ref, "center")
        line(left, y-102, right, y-102, dim)
        baseline = location(1 if log else 0)
        for i, (name, value) in enumerate(zip(categories, values)):
            v = y-39-25*i
            x = location(value)
            label(9, v-3, name)
            line(baseline, v, x, v, color, 1.6)
            page.setFillColor(color)
            if log:
                page.rect(x-3.1, v-3.1, 6.2, 6.2, fill=1, stroke=0)
            else:
                page.circle(x, v, 3.5, fill=1, stroke=0)
            number = f"{value:.{i+1}f}" if log else f"{value:.2f}"
            label(495, v-3, number, 9.0, color, True, "right")
        label((left+right)/2, y-129, axis, 9, ink, False, "center")

    panel(302, "(a)   HD 206893 B", "600-day satellite period. Both the satellite and a possible planet around A follow circular orbits.",
          "Conditional 99% upper mass limit (Jupiter masses)",
          ["Revised astrometry", "Shared error of 0.1 mas", "Omit Gaia astrometry of A"],
          mass, [0, 0.5, 1, 1.5, 2])
    line(9, 161, 495, 161, grid, 0.8)
    panel(141, "(b)   CD-35 2722 B", "Same 22 nights with three spectral models. Values above unity favour a satellite.",
          "Satellite Bayes factor (logarithmic scale)",
          ["Rigid line shifts", "External synthetic template", "Coupled line shape and RV"],
          factors, [0.01, 0.1, 1, 10, 100], log=True)
    page.showPage()
    page.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check source values with the standard library only")
    args = parser.parse_args()
    m, k = measurements()
    print("Survey counts, host models, mass limits, spectral tests and population benchmark verified.")
    if not args.check:
        import fitz
        draw(m, k)
        with fitz.open(PDF) as document:
            document[0].get_pixmap(matrix=fitz.Matrix(3, 3), alpha=False).save(PREVIEW)
