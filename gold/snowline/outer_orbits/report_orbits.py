"""Draw the illustrated orbit report from the numerical results with ReportLab."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "selection"))
import report as r
from report import (
    page,
    section,
    body,
    txt,
    rect,
    line,
    dot,
    note,
    table,
    fmt,
    pct,
    L,
    R,
    B,
    F,
    T,
    INK,
    DARK,
    GREY,
    TEAL,
    PALE,
    LIGHT,
    BLUE,
    WARM,
    RULE,
)

OUT = HERE / "output/pdf/Outer_orbits_EN.pdf"
CLS = "https://arxiv.org/pdf/2105.11583"
HIRES = "https://arxiv.org/pdf/2509.06072"
GAIA = "https://arxiv.org/pdf/2612.15775"
GAPS = "https://arxiv.org/pdf/2507.19063"
HAND = "https://arxiv.org/pdf/2612.06266"
FENG = "https://doi.org/10.3847/1538-4365/ac7e57"
AN = "https://arxiv.org/pdf/2508.08374"
PAIR = "https://academic.oup.com/mnras/article/480/1/35/5050379"
AAT = "https://arxiv.org/abs/1205.2765"
KAL = "https://arxiv.org/pdf/2612.15394"
NASA = "https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html"
CALS = [26161, 33636, 68988]
FIVE = [142, 62364, 72659, 156279, 204313]
TWO = [169830, 183263]
ALL = CALS + FIVE + TWO


@lru_cache(maxsize=None)
def data(file):
    base = HERE if file.startswith("@") else HERE / "inventory"
    with (base / "results" / (file.lstrip("@") + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def select(file, **tests):
    return [a for a in data(file) if all(a[k] == str(v) for k, v in tests.items())]


def one(file, **tests):
    a = select(file, **tests)
    if len(a) != 1:
        raise ValueError((file, tests, len(a)))
    return a[0]


def ref(hd, mode=None, law="reference"):
    key = mode or ("updated" if hd in CALS else "gaps" if hd == 72659 else "joint")
    return one(("@" if hd in CALS else "") + "sensitivity", hd=hd, mode=key, variant=law)


def q(hd, field, d=2, mode=None):
    return fmt(ref(hd, mode)[field + "_p50"], d)


def span(row, key, digits=2):
    return "–".join(fmt(row[key + "_" + k], digits) for k in ("p16", "p84"))


def probability(x):
    return "<0.1%" if float(x) < 0.001 else ">99.9%" if float(x) > 0.999 else pct(x)


def hdname(hd):
    return "HD " + str(hd)


def finish():
    r.c.showPage()


def opening():
    page(
        1,
        "Ten systems    /    Results",
        "Which companions stay in the sample?",
        "Two of the five published wide companions pass both cuts in more than 98% of draws. A third has a poorly determined orbit. A separate California target, HD 68988 c, is a strong candidate for a longer observing baseline.",
        [("Cui et al.", r.CU), ("California Legacy", CLS), ("Handley et al.", HAND)],
    )
    section(179, "Ten systems with radial velocities and two astrometric epochs")
    body(
        201,
        "Dots show fitted medians. Lines span the central 68% of each distribution. Green bands mark the cuts. The last column counts draws that pass both together.",
        232,
        10.65,
        14.0,
    )
    cols = [
        ("mj", 139, 294, 50, 10, 20, [0, 10, 20, 30, 40, 50], "Mass in Jupiter masses"),
        ("au", 330, 479, 30, 5, 20, [0, 5, 10, 15, 20, 25, 30], "Semimajor axis in au"),
    ]
    txt(L, 254, "Target", 9.8, B, GREY)
    txt(R - 2, 254, "Both cuts", 9.8, B, GREY, "right")
    for key, left, right, limit, lo, hi, ticks, name in cols:
        axis = lambda x: left + float(x) / limit * (right - left)
        txt((left + right) / 2, 254, name, 9.8, B, GREY, "mid")
        rect(axis(lo), 284, axis(hi) - axis(lo), 304, PALE)
        for t in ticks:
            txt(axis(t), 274, t, 8.7, F, GREY, "mid")
            line(axis(t), 284, axis(t), 588, LIGHT, 0.55)
        for j, hd in enumerate(ALL):
            y = 296 + j * 29 + (j >= 3) * 10 + (j >= 8) * 10
            col = BLUE if hd in CALS else TEAL if hd in FIVE else WARM
            a = ref(hd)
            low, mid, high = [axis(a[key + "_" + v]) for v in ("p16", "p50", "p84")]
            if high > right or low < left:
                raise ArithmeticError("Axis outside range")
            line(low, y, high, y, col, 2.1)
            dot(mid, y, 3.55, col)
            if key == "mj":
                txt(L, y + 3, hdname(hd), 10.4, B, col)
                txt(R - 2, y + 3, probability(a["in_both"]), 10.3, B, INK, "right")
    for y in [279, 373, 528, 593]:
        line(L, y, R, y)
    for x, label, col in [
        (L, "Three California cases", BLUE),
        (210, "Five listed wide orbits", TEAL),
        (396, "Two possible additions", WARM),
    ]:
        dot(x + 4, 618, 3.35, col)
        txt(x + 13, 621, label, 9.55, B, col)
    body(
        650,
        "We require 10 to below 20 Jupiter masses and 5 to below 20 au. The quoted fractions describe these named objects under the fitted model. The list was chosen from published detections.",
        686,
        10.9,
        14.7,
    )
    note(
        699,
        75,
        "The survey question is separate",
        "Use the main snow-line report for the mass trend among Gaia detections and the survey simulations. These ten fits help decide which objects deserve follow-up.",
    )
    finish()


def inputs():
    page(
        2,
        "Observations    /    Method",
        "What the observations constrain",
        "The velocities measure the orbit along the line of sight. Gaia measures the motion across the sky. The earlier Hipparcos position helps distinguish orbital curvature from steady motion, especially when an orbit spans decades.",
        [("Gaia epochs", r.EPOCHS), ("Brandt", r.HG), ("OpenOrbit", r.OO), ("HIRES", HIRES)],
    )
    section(176, "Observations in the adopted fits")
    rows = []
    for hd in ALL:
        a = ref(hd)
        n = a["rv_visits" if hd in CALS else "visits"]
        rows.append(
            [hdname(hd), n, a["transits"], a["historical"], q(hd, "period_yr", 2), q(hd, "e", 3)]
        )
    table(
        209,
        [51, 179, 261, 345, 461, 543],
        ["Target", "Velocities", "Gaia visits", "HIP scans", "Period, years", "Eccentricity"],
        rows,
        step=21.5,
        fs=10.4,
        hs=9.3,
    )
    body(
        457,
        "The table lists one companion per system. We model additional known signals at the same time. The 1,043 Hipparcos scans determine how each earlier position responds to the orbit. They supply one two-coordinate position per target. A separate series for HD 142 B is on page 5.",
        513,
        10.7,
        14.4,
    )
    section(543, "One orbit must account for both kinds of motion")
    body(
        565,
        "We fit each velocity series with its own offset and additional scatter. The same orbital period, orientation and phase enter the Gaia transit positions. The sky fit allows the parallax and angular orbit size to change together. An extra 0.05 milliarcseconds per year in each historical proper-motion component allows for uncertain frame calibration.",
        631,
        10.85,
        14.6,
    )
    body(
        646,
        "The fitted reflex orbit fixes a mass function. We solve the two-body equation separately for each draw of the host mass. An almost face-on orbit can imply a much larger companion mass than its radial velocities alone suggest.",
        688,
        10.85,
        14.6,
    )
    note(
        702,
        71,
        "When these masses can be misleading",
        "An unresolved luminous secondary shifts the centre of light. Additional companions, evolving stellar activity or errors shared between visits could also affect the fitted orbit.",
    )
    finish()


def california():
    page(
        3,
        "California Legacy    /    Timing",
        "What a longer baseline changes",
        "For HD 26161, extending the time series raises the median mass by about eight Jupiter masses. The same change has little effect on HD 33636 b and HD 68988 c. The three targets share measurements with earlier studies.",
        [("Rosenthal et al.", CLS), ("Teklu et al.", HIRES), ("An et al.", AN), ("Gaia DR4", GAIA)],
    )
    section(177, "Median companion mass in Jupiter masses")
    rows = []
    for label, key in [
        ("Published CLS velocities", "joint"),
        ("Updated through the CLS cutoff", "early"),
        ("All updated velocities", "updated"),
        ("All updated, without Hipparcos", "updated_gaia"),
    ]:
        rows.append([label] + [q(hd, "mj", 2, key) for hd in CALS])
    table(
        209,
        [51, 322, 432, 543],
        ["Input series"] + [hdname(hd) for hd in CALS],
        rows,
        bold=2,
        step=23,
    )
    body(
        334,
        "We replaced the original HIRES observations with a recalibrated series. The middle two rows isolate the effect of later dates. The last row retains the velocities and Gaia astrometry.",
        370,
        10.65,
        14.3,
    )
    section(398, "Later velocities withheld from the early fits")
    body(
        420,
        "For HD 26161 we compare means of the first and last five held-out visits. For HD 68988 we compare its first and last held-out visit. Only one later visit exists for HD 33636.",
        453,
        10.8,
        14.6,
    )
    rows = []
    for hd in (26161, 68988):
        a = one("@time_test", hd=hd)
        rows.append(
            [
                hdname(hd),
                a["heldout"],
                fmt(a["change"], 1),
                fmt(a["change_p50"], 1),
                fmt(a["change_p16"], 1) + " to " + fmt(a["change_p84"], 1),
            ]
        )
    table(
        485,
        [51, 195, 306, 408, 543],
        ["Target", "Visits", "Measured", "Predicted", "68% range, m/s"],
        rows,
    )
    body(
        563,
        "The HD 26161 change lies close to the lower edge of the 68% prediction interval. Three of the 22 individual velocities fall outside the 95% intervals. Allowing for one unusually noisy measurement still gives a median mass near 39 Jupiter masses.",
        614,
        10.85,
        14.4,
    )
    body(
        637,
        "HD 33636 b gives an inclination near 78 degrees, consistent with the Gaia revision of the older result. HD 68988 c has a median eccentricity near 0.41. Removing a fitted activity signal shifts it to 0.43.",
        682,
        10.85,
        14.4,
    )
    note(
        698,
        75,
        "Uncertainty in the historical position matters for partial orbits",
        "Doubling the historical frame allowance moves the period of HD 26161 from about 51 to 62 years. Its mass remains above the 20 Jupiter-mass cut.",
    )
    finish()


def original():
    page(
        4,
        "Cui et al.    /    Five refits",
        "Two of the five cases look stable",
        "HD 62364 and HD 156279 stay in the wide group with high probability under the adopted models. Two other masses move below the cut. For HD 72659, plausible orbits span the 20 au boundary.",
        [("Cui et al.", r.CU), ("Feng et al.", FENG), ("HD 62364", KAL), ("GAPS", GAPS)],
    )
    section(177, "Published and refitted companion masses in Jupiter units")
    rows = []
    for hd in FIVE:
        a = ref(hd)
        b = one("comparison", hd=hd, mode=a["mode"])
        rows.append(
            [hdname(hd), fmt(b["mj"]), q(hd, "mj"), span(a, "mj"), q(hd, "au"), q(hd, "e", 3)]
        )
    table(
        210,
        [51, 199, 275, 386, 470, 543],
        ["Target", "Published", "Refit", "68% range", "Axis, au", "Ecc."],
        rows,
    )
    body(
        356,
        "The refit columns give medians. The range is for mass alone. The calculation on page 1 tests the joint mass and radius cut on each draw, preserving the correlations.",
        400,
        10.7,
        14.4,
    )
    section(421, "Do the older periods still fit?")
    rows = []
    for hd in FIVE:
        a = ref(hd)
        b = one("comparison", hd=hd, mode=a["mode"])

        def loss(key):
            return fmt(one("profiles", hd=hd, mode=a["mode"], condition=key)["difference"])

        rows.append(
            [
                hdname(hd),
                fmt(b["years"]),
                q(hd, "period_yr"),
                loss("catalogue_period"),
                loss("catalogue_period_mass"),
            ]
        )
    table(
        454,
        [51, 202, 293, 407, 543],
        ["Target", "Cui, years", "Refit, years", "Fix period", "Fix period + mass"],
        rows,
    )
    body(
        598,
        "The last columns show the loss in natural log likelihood after refitting the other parameters. Smaller values mean that the constraint costs little. These are local comparisons. We do not use them as probabilities or assign detection significances.",
        653,
        10.8,
        14.6,
    )
    note(
        684,
        89,
        "HD 204313 shows why a period match is insufficient",
        "A 20.06-year period costs only 0.96 in log likelihood, yet adding the 15.23 Jupiter-mass constraint costs much more. Allowing the stellar mass to change with a Gaussian penalty still gives a loss of about 14. The adopted long-period signal itself is uncertain.",
    )
    finish()


def binary():
    page(
        5,
        "HD 142    /    Stellar companion",
        "A nearby star changes the orbit",
        "The resolved secondary lies about 101 au away in projection. Its gravitational pull can mimic part of the primary’s long-period motion. We can check the direction of that force using Gaia observations of the secondary itself.",
        [("SPHERE imaging", PAIR), ("AAT velocities", AAT), ("Gaia data", r.EPOCHS)],
    )
    section(177, "Acceleration of the secondary toward the primary")
    body(
        198,
        "Dots and bars give the fitted component and one standard deviation, in milliarcseconds per year squared. Positive values indicate acceleration toward HD 142 A.",
        230,
        10.7,
        14.3,
    )
    tests = [
        ("all", "All 104 visits"),
        ("no_field", "No field template"),
        ("first_dropped", "Drop first quarter-year"),
        ("last_dropped", "Drop last quarter-year"),
        ("odd", "One half of visits"),
        ("even", "Other half"),
    ]
    x = lambda v: 225 + v * 2250
    for t in (0, 0.03, 0.06, 0.09, 0.12):
        txt(x(t), 258, fmt(t), 9, F, GREY, "mid")
        line(x(t), 269, x(t), 410, GREY if not t else RULE, 0.75)
    for j, (key, label) in enumerate(tests):
        a = one("secondary_acceleration", case=key)
        y = 282 + j * 23
        mu, sd = map(float, (a["along"], a["along_error"]))
        col = TEAL if not j else BLUE
        txt(L, y + 3, label, 10.4, B if not j else F, col)
        line(x(mu - sd), y, x(mu + sd), y, col, 1.7)
        dot(x(mu), y, 3.4, col)
    body(
        434,
        "The inward component is 0.081 ± 0.014, and the perpendicular component is −0.007 ± 0.018. The secondary supports a binary contribution. Its acceleration alone cannot locate the two stars along the line of sight.",
        477,
        10.7,
        14.4,
    )
    section(505, "Effect on the inferred planetary companion")
    rows = []
    for m, label, law in [
        ("no_binary", "Omit the stellar orbit", "reference"),
        ("joint", "Include stellar orbit", "reference"),
        ("joint", "Also use secondary positions", "secondary"),
        ("slow_binary", "Slower relative motion", "reference"),
    ]:
        a = ref(142, m, law)
        rows.append(
            [
                label,
                fmt(a["period_yr_p50"]),
                fmt(a["mj_p50"]),
                fmt(a["e_p50"], 3),
                probability(a["in_both"]),
            ]
        )
    table(
        537,
        [51, 300, 385, 457, 543],
        ["Assumption", "Years", "Jupiters", "Ecc.", "Both cuts"],
        rows,
        bold=1,
    )
    body(
        659,
        "We propagate a bound stellar orbit with unknown depth at the measured relative velocity. The last row lowers the radial component from 3.764 to 2.964 km/s. The other orbital elements are fitted again.",
        706,
        10.75,
        14.5,
    )
    body(
        732,
        "The catalogue velocity can include motion from the inner systems. The geometry and stellar masses in the propagation remain assumptions.",
        767,
        10.75,
        14.5,
    )
    finish()


def long_period():
    page(
        6,
        "HD 72659    /    Independent velocities",
        "A good prediction can leave a long tail",
        "For HD 72659 we held back an entire instrument. The other velocities and the two astrometric epochs predict its main velocity swing. Including the extra observations still leaves a broad range of orbital periods.",
        [("Ruggieri et al.", GAPS), ("Cui et al.", r.CU), ("HIRES", HIRES)],
    )
    a = data("gaps_curve")
    section(177, "HARPS-N velocities, relative to their mean")
    dot(L + 5, 201, 2.9, WARM)
    txt(L + 14, 204, "Measured", 9.6, B, WARM)
    line(147, 201, 166, 201, BLUE, 1.8)
    txt(174, 204, "Median prediction", 9.6, B, BLUE)
    rect(287, 195, 18, 9, "#d6e9f8")
    txt(312, 204, "95% orbit range", 9.6, B, BLUE)
    txt(R, 204, "Velocity in m/s", 9.5, F, GREY, "right")
    x = lambda t: 82 + (t - 2013.0) * 43.8
    y = lambda v: 230 + (50 - v) * 1.54
    for z in [-50, -25, 0, 25, 50]:
        txt(68, y(z) + 3, fmt(z, 0), 9, F, GREY, "right")
        line(76, y(z), R, y(z), GREY if z == 0 else RULE, 0.65)
    for year in range(2013, 2024, 2):
        txt(x(year), 415, str(year), 9.5, F, GREY, "mid")
    xpos = lambda z: x(2000 + (float(z["jd"]) - 2451545.0) / 365.25)
    grid = data("gaps_grid")
    outline = [
        (xpos(z), r.H - y(float(z[k])))
        for k, seq in [("p025", grid), ("p975", grid[::-1])]
        for z in seq
    ]
    band = r.c.beginPath()
    band.moveTo(*outline[0])
    for point in outline[1:]:
        band.lineTo(*point)
    band.close()
    r.c.setFillColor(r.HexColor("#d6e9f8"))
    r.c.drawPath(band, stroke=0, fill=1)
    for first, last in zip(grid, grid[1:]):
        line(xpos(first), y(float(first["p50"])), xpos(last), y(float(last["p50"])), BLUE, 1.45)
    for z in a:
        dot(xpos(z), y(float(z["observed"])), 1.9, WARM)
    b = one("gaps_prediction", test="quartiles", extra=2)
    body(
        441,
        "The mean velocity changed from the first 22 visits to the last 22 by "
        + fmt(b["observed"], 1)
        + " m/s. The median forecast was "
        + fmt(b["p50"], 1)
        + " m/s with a 68% range of "
        + fmt(b["p16"], 1)
        + " to "
        + fmt(b["p84"], 1)
        + " m/s, allowing 2 m/s of extra noise. The shaded orbit range excludes measurement noise.",
        498,
        10.7,
        14.5,
    )
    section(523, "What changes with the 91 additional measurements?")
    rows = []
    for m, label in [("joint", "Held out"), ("gaps", "Included")]:
        b = ref(72659, m)
        rows.append(
            [
                label,
                fmt(b["period_yr_p50"], 1),
                span(b, "period_yr", 1),
                fmt(b["mj_p50"], 1),
                fmt(b["au_p50"], 1),
                probability(b["in_both"]),
            ]
        )
    table(
        554,
        [51, 209, 316, 401, 473, 543],
        ["HARPS-N", "Years", "68% in years", "Jupiters", "Axis, au", "Both cuts"],
        rows,
        bold=1,
    )
    body(
        631,
        "Fixing the period and mass at 50.83 years and 12.82 Jupiter masses costs 0.44 in log likelihood. At 97.1 years and 19.4 Jupiter masses the loss is 1.50. Both published solutions remain plausible after refitting the other elements.",
        684,
        10.8,
        14.6,
    )
    note(
        697,
        77,
        "A numerical warning",
        "A single orbit carried 17% of the weight in one direct integration. We repeated both fits with a sequence of intermediate distributions. The table uses those results. See page 10.",
    )
    finish()


def scale():
    page(
        7,
        "Membership    /    Host mass",
        "Stellar mass can change the list",
        "Two systems below 10 Jupiter masses in the published comparison lie above that threshold in a more recent analysis. Our fits also put both above it. The stellar mass matters differently in each case.",
        [("Cui et al.", r.CU), ("Handley et al.", HAND), ("Star data", CLS), ("NASA", NASA)],
    )
    section(180, "Two additions suggested by the literature")
    rows = []
    for hd in TWO:
        b = one("handley_matches", host="HD" + str(hd))
        rows.append(
            [
                hdname(hd),
                fmt(b["old_mj"]),
                fmt(b["new_mj"]),
                q(hd, "mj"),
                q(hd, "au"),
                q(hd, "e", 3),
            ]
        )
    table(
        213,
        [51, 193, 281, 369, 461, 543],
        ["Host", "Cui", "Handley", "This fit", "Axis, au", "Ecc."],
        rows,
    )
    body(
        292,
        "The three masses refer to the same identified companion, in Jupiter units. We match periods before comparing solutions. The studies share data. The two new fits use 435 distinct velocities after removing seven identical APF repeats.",
        342,
        10.7,
        14.5,
    )
    section(370, "How often each companion meets the cuts")
    body(
        392,
        "Hold each fitted reflex orbit fixed. Change the assumed stellar mass by 10% in either direction and integrate over its stated uncertainty. Only the third row uses the inner interval of 2 to below 5 au.",
        441,
        10.75,
        14.5,
    )
    rows = []
    for hd in (62364, 156279, 169830, 183263):
        a = one("host_scale", hd=hd, scale="reference")
        name = "inner" if hd == 169830 else "outer"
        rows.append(
            [hdname(hd), fmt(a["host"], 3) + " ± " + fmt(a["sigma"], 3)]
            + [
                probability(one("host_scale", hd=hd, scale=k)[name])
                for k in ("minus10", "reference", "plus10")
            ]
        )
    table(
        470,
        [51, 263, 353, 449, 543],
        ["Host", "Solar masses", "−10%", "Reference", "+10%"],
        rows,
        bold=3,
    )
    noisy = select("visit_refit", hd=183263, mode="joint")
    if len(noisy) != 4:
        raise ValueError("Both velocity noise models need two integrations")

    def bounds(key):
        values = [float(v[key]) for v in noisy]
        return pct(min(values)) + " to " + pct(max(values))

    body(
        595,
        "Allowing one unusually noisy measurement in the two HD 183263 fits gives "
        + bounds("in_bin")
        + " membership across the repeats. Lowering the adopted stellar mass by 10% gives "
        + bounds("lower_scale")
        + ". The older period and radius medians imply a host near 1.05 solar masses, close to this lower scale.",
        658,
        10.7,
        14.5,
    )
    note(
        684,
        89,
        "The stellar selection also matters",
        "The adopted host mass of HD 169830 is just above 1.4 solar masses. About 44% of draws satisfy the 0.6–1.4 stellar interval and the companion cuts together. The 10% shifts above illustrate sensitivity. They can exceed the measured uncertainty by several times.",
    )
    finish()


def contrast():
    page(
        8,
        "Membership    /    Eccentricity",
        "The contrast depends on who qualifies",
        "In the published 10 to below 20 Jupiter-mass list, eight inner and five outer companions differ in mean eccentricity by 0.216. Updating the outer orbits and retesting membership reduces that difference. Admitting new cases can raise it again.",
        [("Cui et al.", r.CU), ("CLS and Gaia", HAND), ("Survey", CLS)],
    )
    section(178, "Mean eccentricity at 2–5 au minus the mean at 5–20 au")
    body(
        199,
        "Dots show the mean difference in 131,072 assignments. Bars span the central 95% across draws. We hold the eight published inner eccentricities fixed. No survey weights enter.",
        235,
        10.75,
        14.4,
    )
    rows = [
        ("Original five refits only", "original_only"),
        ("Allow both additions", "possible_additions"),
        ("Cut on central host mass", "central_host"),
        ("Draw host masses", "draw_host"),
    ]
    lo, hi = -0.045, 0.35
    x = lambda v: 215.0 + (v - lo) / (hi - lo) * 287
    for z in (0.0, 0.1, 0.2, 0.3):
        txt(x(z), 262, fmt(z, 1), 9.2, F, GREY, "mid")
        line(x(z), 271, x(z), 422, GREY if z == 0 else RULE, 0.7)
    for j, (label, k) in enumerate(rows):
        a = one("migration", omit=0, rule=k)
        y = 292 + 37 * j
        l, v, h = [float(a[name]) for name in ("p025", "mean_diff", "p975")]
        if l < lo or h > hi:
            raise ValueError((l, h))
        col = TEAL if j == 0 else BLUE
        txt(L, y + 3, label, 10.6, B, col)
        line(x(l), y, x(h), y, col, 2.0)
        dot(x(v), y, 3.8, col)
        txt(R, y + 3, fmt(v, 3), 10.2, B, col, "right")
    body(
        451,
        "The last two rules apply the 0.6–1.4 solar-mass interval to the additions only. The central mass admits HD 183263 c and excludes HD 169830 c. Repeating the cut on each draw allows the latter to enter some realizations.",
        505,
        10.8,
        14.6,
    )
    section(535, "Small changes in the list have large effects")
    q = one("host_contrast", rule="original_only", scale="reference")
    a = [
        one("host_contrast", rule="draw_host", scale=tag)
        for tag in ("reference", "minus10", "plus10")
    ]
    b = [float(z["mean_diff"]) for z in select("migration", rule="draw_host") if z["omit"] != "0"]
    body(
        557,
        "The five original refits leave an average of "
        + fmt(q["mean_o"])
        + " qualifying outer companions. Allowing additions with stellar mass draws raises this to "
        + fmt(a[0]["mean_o"])
        + ". Omitting one of the 15 hosts at a time moves the latter mean contrast from "
        + fmt(min(b), 3)
        + " to "
        + fmt(max(b), 3)
        + ".",
        614,
        10.85,
        14.6,
    )
    body(
        633,
        "Lowering all seven adopted stellar masses by 10% gives a contrast of "
        + fmt(a[1]["mean_diff"], 3)
        + " under the last rule. Raising them by 10% gives "
        + fmt(a[2]["mean_diff"], 3)
        + ". These averages sum over all possible group assignments.",
        683,
        10.85,
        14.6,
    )
    note(
        699,
        74,
        "This is a sensitivity calculation for named systems",
        "The intervals omit uncertainty in the other eight orbits, the missing survey targets and selection for follow-up. They cannot establish a population difference.",
    )
    finish()


def priorities():
    page(
        9,
        "Follow-up    /    Forecast",
        "Where two more velocities would help",
        "For a reliable fractional gain in eccentricity precision, prioritize HD 68988 c. The reference model gives a larger absolute improvement for HD 72659 c. That ordering changes across orbit samples and prior choices.",
        [("California Legacy", CLS), ("An et al.", AN), ("Cui et al.", r.CU)],
    )
    section(178, "Projected change in eccentricity uncertainty")
    d = sorted(select("priorities", noise=6, years=5), key=lambda a: int(a["rank_absolute"]))
    if (
        len(d) != 10
        or int(d[0]["hd"]) != 72659
        or int(max(d, key=lambda r: float(r["gain"]))["hd"]) != 68988
    ):
        raise ValueError("Verify ranking")
    order = {142: "Sep", 156279: "Jun", 169830: "Jun", 183263: "Jul", 204313: "Aug"}
    rows = []
    for a in d:
        hd = int(a["hd"])
        rows.append(
            [
                hdname(hd),
                order.get(hd, "Jan"),
                fmt(a["start"], 4),
                fmt(a["after"], 4),
                fmt(a["absolute"], 4),
                pct(a["gain"]),
            ]
        )
    table(
        210,
        [51, 203, 294, 376, 466, 543],
        ["Target", "Month", "Now", "With pair", "Decrease", "Gain"],
        rows,
        bold=0,
        step=21.8,
    )
    body(
        459,
        "Two measurements on the same instrument, each with 6 m/s effective error, fall on the 15th of the indicated month in 2027 and 2032. We rank by the decrease in the root of the expected variance. Small gains can round to zero.",
        510,
        10.75,
        14.5,
    )
    a = one("prediction_loss", hd=72659, mode="gaps", quantity="in_bin", years=5)
    section(539, "What we could learn about HD 72659 c")
    body(
        561,
        "For HD 72659 c the same pair would reduce the expected squared error of the wide-group probability by "
        + pct(a["fractional_gain"])
        + ". Its predicted gain in eccentricity precision falls from 16% to 10% if we omit HARPS-N. A constant velocity offset cancels in the two-visit difference.",
        618,
        10.85,
        14.6,
    )
    body(
        640,
        "For HD 68988 c the current uncertainty of 0.0348 would fall to 0.0135, 0.0197 or 0.0267 at effective per-visit errors of 3, 6 or 12 m/s. Omitting the fitted activity term reduces the five-year gain at 6 m/s to about 26–35% across shifted dates.",
        688,
        10.8,
        14.5,
    )
    note(
        702,
        72,
        "Why the top two can trade places",
        "Testing on one independent run at a time gives absolute decreases of 0.009 to 0.028 for HD 72659 c and 0.0149 to 0.0154 for HD 68988 c. The dates illustrate the season.",
    )
    finish()


def numerics():
    page(
        10,
        "Reproducibility    /    Limits",
        "How stable are the computations?",
        "A direct integration gave one very long orbit enough weight to change the answer for HD 72659 c. We used a second sampling method for both versions of that system. We keep all of the earlier calculations for comparison.",
        [("Source project", r.DOC + "gold/snowline"), ("OpenOrbit", r.OO), ("Brandt", r.HG)],
    )
    section(178, "Checks on the fraction passing both cuts for HD 72659")
    rows = []

    def limits(a):
        return pct(min(a)) + " to " + pct(max(a))

    for tag, label in [("joint", "Without HARPS-N"), ("gaps", "With HARPS-N")]:
        direct = select("importance", mode=tag, hd=72659)
        end = select("bridge", mode=tag, updates=24)
        if len(end) != 4:
            raise ValueError("Check repetitions")
        rows.append(
            [
                label,
                limits([float(z["in_both"]) for z in direct]),
                pct(max(float(z["largest"]) for z in direct)),
                limits([float(z["in_both"]) for z in end]),
            ]
        )
    table(
        211,
        [51, 297, 406, 544],
        ["Data set", "Direct runs", "Top weight", "Annealed runs"],
        rows,
        step=24,
    )
    body(
        291,
        "The ranges show the smallest and largest estimates in two direct integrations or four annealed runs. The top weight refers to one point in a direct integration. The annealed estimates use 8,192 particles per run and the same orbital likelihood and priors.",
        352,
        10.8,
        14.6,
    )
    section(380, "Separating numerical stability from the period prior")
    cap = ref(72659, "gaps", "cap_120yr")
    full = ref(72659)
    body(
        402,
        "Our broad period prior allows 20.5 to 329 years, with equal weight per log interval. Lowering the upper bound to 120 years leaves both literature periods in play and changes the fraction meeting both cuts from "
        + pct(full["in_both"])
        + " to "
        + pct(cap["in_both"])
        + ". Repeated fits can agree within a model even when that assumption matters.",
        470,
        10.9,
        14.7,
    )
    large = select("deeper_bridge", mode="gaps", updates=40)
    extra = one("deeper_forecast", series="large", comparison="pooled", variant="reference")
    if len(large) != 4:
        raise ValueError("Check larger run count")
    body(
        488,
        "Four new runs with HARPS-N and 16,384 particles each give "
        + limits([float(z["in_both"]) for z in large])
        + " membership. The predicted absolute decrease on page 9 changes from 0.0178 to "
        + fmt(extra["absolute"], 4)
        + ". Pooling all eight runs gives "
        + fmt(one("deeper_forecast", series="cross", comparison="pooled", variant="reference")["absolute"], 4)
        + ", effectively tied with HD 68988 c.",
        547,
        10.85,
        14.6,
    )
    section(564, "What the original survey still needs")
    body(
        586,
        "Cui et al. report 55 orbits on 54 of 790 stars. The remaining 736 do not have a complete published record of target selection and follow-up. A planning calculation with 75 effective inner measurements, scatter 0.26 and a mean difference of 0.15 requires about 35 effective outer companions for 80% power at a two-sided 5% threshold.",
        664,
        10.8,
        14.5,
    )
    note(
        688,
        86,
        "Reproduce this report",
        "Start with outer_orbits/README.md and REPRODUCE.md. The inventory folder contains the seven additional fits, the stellar-mass tests and the combined ranking. The archived measurements and numerical draws support the offline checks.",
    )
    finish()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    render(args.out)


def render(path):
    pages = (
        opening,
        inputs,
        california,
        original,
        binary,
        long_period,
        scale,
        contrast,
        priorities,
        numerics,
    )
    r.NN = len(pages)
    r.SECTION_LABEL = "ORBITS"
    r.MASTHEAD = "GAIA DR4     /     WIDE COMPANIONS"
    r.c = r.Canvas(str(path), pagesize=(r.W, r.H), pageCompression=1, invariant=1)
    r.c.setTitle("Ten companion orbits with velocities, Hipparcos and Gaia DR4")
    r.c.setSubject("Classification, eccentricity and planning further measurements")
    r.c.setAuthor("Gaia DR4 Snowline project")
    for fn in pages:
        fn()
    r.c.save()
    print(path)


if __name__ == "__main__":
    main()
