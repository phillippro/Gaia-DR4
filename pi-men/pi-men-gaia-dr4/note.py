from matplotlib import get_data_path
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as C
from reportlab.lib.utils import simpleSplit

for k, f in [("R", ""), ("B", "-Bold"), ("M", "Mono")]:
    fm.registerFont(
        TTFont(
            k, str(Path(get_data_path()) / "fonts" / "ttf" / "DejaVuSans") + f + ".ttf"
        )
    )
c = Canvas("Pi_Men_Joint_Fit.pdf", pagesize=(595, 842))
c.setTitle("π Mensae b | Testing the Gaia DR4 orbit")
nav = "#132F49"
teal = "#006F70"
sl = "#465F73"
pale = "#E9F4F3"


def txt(x, y, s, z=10, f="R", col=nav):
    c.setFillColor(C(col))
    c.setFont(f, z)
    c.drawString(x, 842 - y, s)
    assert fm.stringWidth(s, f, z) + x < 564, (s, x)


def box(x, y, w, h, col):
    c.setFillColor(C(col))
    c.rect(x, 842 - y - h, w, h, fill=1, stroke=0)


def start(i, tag, title):
    global y
    box(0, 0, 595, 7, teal)
    txt(
        44,
        40,
        "GAIA DR4    /    π MENSAE                                      " + tag,
        9,
        "B",
        teal,
    )
    txt(44, 83, title, 23, "B")
    y = 113
    box(44, 791, 507, 1, pale)
    txt(
        44,
        811,
        "HD 39091     /     HIP 26394                                      18 DEC 2026",
        8.5,
        "B",
        sl,
    )
    txt(515, 811, f"0{i} / 02", 8, "B", teal)


def end():
    print(y)
    assert y < 797
    c.showPage()


def para(s, z=10.7, col=nav):
    global y
    for l in simpleSplit(s, "R", z, 506):
        txt(44, y, l, z, "R", col)
        y += z * 1.44
    y += 8


def head(s):
    global y
    y += 10
    txt(44, y, s, 13, "B", teal)
    y += 22


def table(rows, xs):
    global y
    y -= 6
    for i, row in enumerate(rows):
        box(44, y, 507, 23, nav if not i else ("#EFF4F7" if i % 2 else "#F9FBFC"))
        for x, v in zip(xs, row.split("|")):
            txt(x, y + 15, v, 9.2, "R" if i else "B", nav if i else "#FFFFFF")
        y += 23
    y += 20


def code(s):
    global y
    rows = s.split("\n")
    box(44, y - 9, 507, len(rows) * 15 + 13, pale)
    for l in rows:
        txt(53, y + 6, l, 9, "M", teal)
        y += 15
    y += 22


def link(s, url):
    global y
    txt(44, y, s, 9.4, "B", teal)
    c.linkURL(url, (44, 842 - y - 4, 550, 842 - y + 10))
    y += 16


start(1, "EPOCH ANALYSIS", "π Men b favours an inclination near 62°")
para(
    "A joint fit to Gaia DR4 epoch astrometry, Hipparcos and four RV instruments gives 61.85° ± 0.72° (formal). The high inclination persists across data selections. The exact DR4 value of 63.34° is more sensitive to the treatment of noise and reference frames."
)
c.drawImage("fit.png", 40, 400, width=515, height=286)
y = 464
para(
    "The Gaia panel subtracts fitted position, proper motion, parallax and colour. Scan direction changes between visits. The RV panel subtracts offsets, secular acceleration and short-period terms. Shading marks approximately ±180 days around periastron.",
    9.1,
    sl,
)
head("Joint solution for the stellar reflex orbit")
table(
    [
        "Parameter|Fit|Interpretation",
        "Period|2088.78 ± 0.42 d|All orbital elements refitted",
        "Eccentricity|0.6417 ± 0.0014|Periastron near BJD 2458390.0",
        "RV semi-amplitude|192.82 ± 0.57 m/s|Sensitive to RV selection",
        "Node / periastron angle|275.61° / −28.76°|Stellar orbit, positive RV recedes",
        "Parallax|54.680 mas|Free in the joint fit",
        "Companion mass|11.22 Jupiter masses|Fixed stellar mass of 1.087 solar masses",
    ],
    [52, 204, 337],
)
para(
    "At fixed stellar mass the formal mass error is 0.08 Jupiter masses. Varying the stellar mass from 1.00 to 1.20 solar masses gives 10.62–11.98 Jupiter masses. This sensitivity range is illustrative. A stellar-mass posterior is needed for a final uncertainty.",
    9.7,
)
end()
start(2, "VALIDATION", "Which assumptions matter?")
table(
    [
        "Test|Inclination|What changed",
        "Gaia alone|61.79° ± 2.52°|Free period, shape and amplitude",
        "Gaia + RV|62.33° ± 0.75°|Hipparcos omitted",
        "Free Hipparcos position|62.32° ± 0.75°|Two frame offsets fitted",
        "Noise floors fitted|61.92° ± 0.67°|Conditional on fitted noise",
        "Gaia floor doubled|61.59° ± 1.23°|0.15 mas per transit",
        "Five-day correlations|61.74° ± 0.77°|Half the floor variance correlated",
        "No periastron visits|62.03° ± 0.87°|13 visits within ±180 d removed",
        "Drop each instrument|61.80°–62.23°|Four refits, range of estimates",
        "Drop each transit|61.57°–62.09°|71 refits",
        "Drop half-year blocks|61.13°–62.57°|11 refits including last partial block",
    ],
    [52, 202, 322],
)
para(
    "Gaia alone gives Δχ² = 14.4 at 51.1° and 26.5 at 45.8° after refitting other parameters on the prograde branch. For the joint fit, fixing 63.34° costs Δχ² = 4.1, falling to 1.9 with the larger noise floor. These comparisons share data with DR4 and earlier studies."
)
head("Data and model")
para(
    "The Gaia file has 80 transit records. The AGIS mask retains 629 CCDs in 71 transits. Unweighted six-parameter regression gives 54.588 mas versus the catalogue 54.587 mas. We average the measurements and design columns by transit and add 0.075 mas in quadrature. The mask differs from the 585 CCDs in the supplementary orbit.",
    10,
)
para(
    "We use 77 Hipparcos-1 abscissae with FAST–NDAC correlations and first-order perspective acceleration. The 772 RVs become 292 nightly points with seven offsets, fixed jitter floors, a 6.267852-day transit-phased term and a 124.6-day sinusoid. No catalogue orbit enters the likelihood. Errors use local least-squares curvature.",
    10,
)
head("Limits and next checks")
para(
    "The selected RVs give a lower amplitude than Damasso et al. (196.1 m/s). Fixing their RV elements gives 62.37° with both astrometric data sets. Check older HARPS velocities, outliers and calibration with Hipparcos-2 before using the formal precision. The inner planet’s unknown node still prevents a unique mutual inclination.",
    10,
)
link(
    "ESA Gaia DR4  /  epoch astrometry",
    "https://gaia.aip.de/metadata/gaiadr4/epoch_astrometry/",
)
link(
    "ESA Hipparcos  /  HIP 26394",
    "https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId=26394",
)
link(
    "Butler et al. 2006  /  NASA Exoplanet Archive",
    "https://exoplanetarchive.ipac.caltech.edu/overview/HD%2039091",
)
link("Damasso et al. 2020  /  ESPRESSO and CORALIE", "https://arxiv.org/abs/2007.06410")
link("Hatzes et al. 2022  /  HARPS Table 3", "https://doi.org/10.3847/1538-3881/ac5dcb")
end()
c.save()
