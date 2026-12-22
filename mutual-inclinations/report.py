"""Rebuild the English research note from the committed screening outputs."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase.pdfmetrics import stringWidth
import pandas as pd
import numpy as np

file = "Gaia_DR4_Mutual_Inclinations.pdf"
c = Canvas(file, pagesize=(595, 842), invariant=1)
c.setTitle("Does inner planet mass predict orbital alignment?")
c.setAuthor("Gaia DR4 mutual inclinations project")
ink = "#132F47"
teal = "#006E69"
gray = "#445E72"
orange = "#AF4927"
pale = "#E7F3F1"
light = "#F2F6F9"
line = "#C2D6DB"
stats = pd.read_csv("hierarchy.csv", index_col="case")
obs = pd.read_csv("orbit_screen.csv", index_col="host")
cov = pd.read_csv("coverage.csv", index_col="host", dtype=str).fillna("")
inp = pd.read_csv("constraints.csv", index_col="host")
assert obs.ngaia.sum() == 0 and len(obs) == 49 and obs.e.count() == 26
assert stats.loc["primary", "n"] == 28 and stats.loc["mass_dex", "n"] == 22


def label(x, y, t, z=10, col=ink, font="Helvetica"):
    assert x + stringWidth(t, font, z) < 557, (t, x, z)
    c.setFillColor(HexColor(col))
    c.setFont(font, z)
    c.drawString(x, y, t)


def box(x, y, w, h, color):
    c.setFillColor(HexColor(color))
    c.rect(x, y, w, h, stroke=0, fill=1)


def page(i, topic, title):
    global y
    if i > 1:
        print(i - 1, round(y))
        c.showPage()
    label(43, 798, "GAIA DR4    /    PLANETARY ARCHITECTURE", 9, teal, "Helvetica-Bold")
    label(552 - stringWidth(topic, "Helvetica", 9), 798, topic, 9, gray)
    box(43, 785, 509, 1, teal)
    label(43, 742, title, 24.5, ink, "Times-Bold")
    y = 718
    box(43, 48, 509, 1, line)
    label(43, 30, "RESEARCH NOTE     /     22 DECEMBER 2026", 8, gray)
    label(511, 30, "0%d   /   06" % i, 9, teal)
    c.bookmarkPage(str(i))
    c.addOutlineEntry(title, str(i))


def p(t, z=10.7, col=ink):
    global y
    a = Paragraph(
        t,
        ParagraphStyle(
            "p",
            fontName="Helvetica",
            fontSize=z,
            leading=z * 1.39,
            textColor=HexColor(col),
        ),
    )
    h = a.wrap(508, 720)[1]
    a.drawOn(c, 43, y - h)
    y -= h + 10


def h(t):
    global y
    y -= 17
    label(43, y, t, 14, teal, "Helvetica-Bold")
    y -= 10


def table(rows, xs, dy=24, sz=9.5):
    global y
    for j, row in enumerate(rows):
        y -= dy
        box(43, y, 509, dy, ink if not j else [light, pale][j % 2])
        for k, (x, t) in enumerate(zip(xs, row.split("|"))):
            font = "Helvetica-Bold" if not j else "Helvetica"
            assert x + stringWidth(t, font, sz) < (xs + [555])[k + 1] - 2, (x, t)
            label(x, y + (dy - sz) / 2 + 1.3, t, sz, "#FFFFFF" if not j else ink, font)
    y -= 12


def interval(r):
    return "%.2f   [%.2f, %.2f]" % (r["median"], r.lo, r.hi)


def stat_table(cases):
    rows = ["Model or sample|N|Ratio and 95% CrI|P(ratio < 1)|d ln Z"]
    for code, title in cases:
        r = stats.loc[code]
        rows.append(
            f"{title}|{int(r.n)}|{interval(r)}|{r.p_negative:.1%}|{r.dlogZ:+.2f}"
        )
    table(rows, [51, 236, 270, 396, 489])


def call(head, text):
    global y
    box(43, y - 65, 509, 65, pale)
    box(43, y - 65, 3, 65, teal)
    label(56, y - 19, head, 11, teal, "Helvetica-Bold")
    a = Paragraph(
        text,
        ParagraphStyle(
            "call",
            fontName="Helvetica",
            fontSize=10.2,
            leading=14,
            textColor=HexColor(ink),
        ),
    )
    height = a.wrap(479, 64)[1]
    assert height <= 30, text
    a.drawOn(c, 56, y - 26 - height)
    y -= 79


page(1, "01     /     MAIN RESULT", "Does inner planet mass predict alignment?")
p(
    "<b>The current data do not establish an independent mass trend.</b> A continuous model mildly favors a narrower distribution for more massive inner planets. A split at 0.3 Jupiter masses shows no clear ordering. Both results allow a substantial change in either direction.",
    12,
)
y -= 3
for j, (n, a, b) in enumerate(
    [
        ("49", "hosts reviewed", "three source lists"),
        ("26", "RV orbit fits", "10 with Hipparcos"),
        ("28", "DR4 summaries", "22 nominal masses"),
        ("0", "DR4 epoch refits", "in this analysis"),
    ]
):
    x = 43 + 129 * j
    box(x, y - 81, 122, 81, light if j != 3 else "#FBF0EB")
    label(x + 10, y - 32, n, 25, teal if j != 3 else orange, "Helvetica-Bold")
    label(x + 10, y - 51, a, 9.8, ink, "Helvetica-Bold")
    label(x + 10, y - 67, b, 9, gray)
y -= 97
p(
    "The counts overlap. No target-level Gaia DR4 along-scan time series could be retrieved for this run. The population analysis uses published DR4 constraints [2, 3] with five eccentricities from local RV fits. It cannot establish what a homogeneous joint epoch analysis would find.",
    10.5,
    gray,
)
h("Mass at fixed period, multiplicity and outer eccentricity")
stat_table(
    [
        ("mass_dex", "Mass multiplied by ten"),
        ("known_mass_split", "Giant / small, nominal masses"),
        ("primary", "Giant / small, proxies allowed"),
    ]
)
p(
    "Ratios compare the angular scale of the outer orbit about the inner orbit. Intervals enclose the central 95% of posterior probability. The last column is the log evidence for adding mass to the same controls. A positive value favors including mass.",
    10,
    gray,
)
r = stats.loc["mass_dex"]
p(
    f"For the 22 systems with nominal masses, the fitted power-law exponent is <b>{r.alpha:.2f} [{np.log10(r.lo):.2f}, +{np.log10(r.hi):.2f}]</b>. The Bayes factor is {np.exp(r.dlogZ):.2f} for a mass term. A negative slope has {r.p_negative:.1%} posterior probability, yet the data give the two models nearly equal support."
)
h("How this changes the interpretation of Xiao et al.")
p(
    "Xiao et al. [1] inferred Rayleigh scales of 6.7° and 18.1° for giants and smaller planets in 19 systems. Their probability of a narrower giant distribution was 95.2%, with a log evidence gain of 0.45. That test concerned minimum inclinations. Here the sample, geometry and conditioning variables all change. The original and current samples overlap."
)
call(
    "The main limitation is sample overlap",
    "All 11 giant hosts are singles under our classification. All eight compact multis are in the low-mass group. No direct mass comparison is possible within the multis.",
)
page(2, "02     /     ORBIT DIAGNOSTICS", "What the time series constrain")
p(
    "The local archive supplied <b>6,628 RV measurements in 26 fitted systems</b> and <b>1,072 Hipparcos-2 abscissae in ten</b> of those systems. Seventeen fits passed the initial checks. Six cover less than a full reference orbit and three hit a boundary or failed to converge."
)
h("Five fits with a published Gaia inclination")
rows = ["Host|RV|Hip|Period (d)|e|K (m/s)|Outer i (deg), 68%"]
for host in ["pi Men", "HD50554", "TOI-1736", "HD137496", "Kepler-94"]:
    a = obs.loc[host]
    rows.append(
        f"{host}|{int(a.nrv)}|{int(a.nhip)}|{a.P_days:.1f}|{a.e:.3f}|{a.K_mps:.1f}|{a.i50:.1f}  [{a.i16:.1f}, {a.i84:.1f}]"
    )
table(rows, [50, 137, 178, 214, 286, 333, 394], 25, 9.4)
p(
    "The last column is a conditional posterior using the Gaia catalogue inclination [2] and a sin i prior. Only pi Men and HD 50554 also have Hipparcos in these five fits. For the other three, the angular information comes exclusively from the catalogue. These are line-of-sight inclinations.",
    10,
    gray,
)
h("Orbit model and checks")
p(
    "A stellar Keplerian shares period, eccentricity, mean anomaly, argument of periastron and velocity amplitude across datasets. Inclination and node set the projected orbit. The stellar semimajor axis follows from K P sqrt(1 - e²) / (2 pi sin i), converted to angle at fixed parallax."
)
p(
    "The search uses a ±30% period window, instrument offsets and fixed inner-period harmonics. Linear nuisance terms are removed by weighted least squares before a soft-L1 fit. The RV error floor is the larger of 3 m/s and the median formal error. Hipparcos uses a 2.16 mas floor with position, motion and parallax corrections projected out."
)
p(
    "<b>TOI-1736 illustrates the risk of an omitted trend.</b> Allowing a linear drift changes the fitted period from about 562 to 570.3 days and e from 0.318 to 0.362. A linear drift is also included for HAT-P-13. These checks do not resolve long-period aliases or stellar activity."
)
call(
    "How the Hipparcos fits enter the population check",
    "Replacing the two relevant catalogue terms with node-marginalized conditional likelihoods changes P(giant scale &lt; small scale) from 47.86% to 47.83%. Each host enters once.",
)
p(
    "The pipeline does not tie the two missions to a single calibrated position and proper motion over three decades. The conditional grids fix the spectroscopic solution. Full joint posteriors and their selection corrections remain outstanding.",
    10,
    gray,
)
page(3, "03     /     POPULATION MODEL", "From sky inclinations to a mass slope")
p(
    "The transit fixes the inner inclination much more precisely than its sky node. The angle between orbital poles therefore remains latent. A line-of-sight offset can place a lower bound on the tilt even when the angle itself is poorly constrained."
)
h("Geometry and likelihood")
p(
    "<b>cos Phi = cos i<sub>in</sub> cos i<sub>out</sub> + sin i<sub>in</sub> sin i<sub>out</sub> cos (Omega<sub>out</sub> - Omega<sub>in</sub>)</b>",
    11,
)
p(
    "At each host, the outer pole follows an axisymmetric von Mises-Fisher distribution about the inner pole. Concentration k = 1/s² uses s in radians. The scale approaches the Rayleigh width for small tilts. The sky-node integral gives a density in cos i<sub>out</sub> proportional to"
)
p(
    "<b>exp(k cos i<sub>in</sub> cos i<sub>out</sub>) I<sub>0</sub>(k sin i<sub>in</sub> sin i<sub>out</sub>).</b> The code normalizes the density, folds the sign ambiguity and integrates over the latent inclination. A symmetric retrograde population cannot be distinguished with these folded summaries."
)
p(
    "For Masuda [2] the observable is |i<sub>out</sub> - 90°|. For Dai et al. [3] the plotted minimum is approximated by the absolute difference between the two unsigned departures from 90°. We convolve the signed outer inclination with Gaussian noise before folding. Unavailable inner offsets are fixed to zero."
)
h("Regression and regularization")
p(
    "The response is ln s in degrees. The following predictors enter additively. Each coefficient has an independent normal prior. Both models fit the same controls on the same hosts."
)
table(
    [
        "Parameter|Predictor or reference|Prior mean|Prior SD",
        "Intercept|Reference scale in degrees|ln 15|0.85",
        "Mass, continuous|log10 (M / 0.1 Jupiter masses)|0|0.70",
        "Mass, alternative split|Indicator for M > 0.3, minus 0.5|0|1.00",
        "Inner period|log10 (P / 10 days)|0|0.75",
        "Multiplicity|Compact multi indicator minus 0.5|0|1.00",
        "Outer eccentricity|(e - 0.35) / 0.30|0|0.60",
    ],
    [51, 196, 397, 483],
    21.5,
    9.3,
)
p(
    "For the continuous model, s is proportional to M raised to alpha. The coefficient of log10 M is alpha times ln 10. For the split model, exponentiating the mass coefficient gives the giant-to-small scale ratio. The widths are population parameters, not measured tilts of individual planets.",
    10.3,
)
p(
    "Integration uses a 0.1° sky grid and 361 log-spaced scales from 0.12° to 700°, clamped at the endpoints. Scrambled Sobol importance sampling uses a Student-t proposal with six degrees of freedom. Two runs of 262,144 draws give split probabilities of 0.4786 and 0.4791.",
    9.8,
    gray,
)
page(4, "04     /     SENSITIVITY", "Which assumptions move the result?")
p(
    "Each row compares giant and low-mass hosts. The point marks the median and the line spans the central 95% posterior interval. The vertical reference marks equal widths. Ratios below one indicate tighter alignment of giant hosts."
)
cases = [
    ("primary", "Baseline split"),
    ("conditional_orbits", "Two conditional orbit grids"),
    ("known_mass_split", "Nominal masses only"),
    ("transit_only", "Strict transit multiplicity"),
    ("no_multis", "Singles only"),
    ("short_singles", "Singles, P up to 10 d"),
    ("source_shift", "Fit source offset"),
    ("prefer_D", "Prefer Dai for six overlaps"),
    ("Dai_only", "Dai sample only"),
    ("all_literature", "Include six Xiao hosts"),
    ("eccentricity_error", "Propagate approximate e errors"),
    ("omit_three_WASP", "Remove three tilted WASPs"),
]


def X(v):
    return 233 + 213 * np.log(v / 0.1) / np.log(80)


for x0, t in [
    (49, "Comparison"),
    (203, "N"),
    (249, "Giant / small scale, log axis"),
    (466, "P(ratio < 1)"),
]:
    label(x0, y - 10, t, 9, teal, "Helvetica-Bold")
y -= 21
for j, (key, name) in enumerate(cases):
    r = stats.loc[key]
    if j % 2 == 0:
        box(43, y - 22, 509, 22, light)
    for v in [0.2, 0.5, 1, 2, 5]:
        box(X(v), y - 22, 1 if v == 1 else 0.35, 22, gray if v == 1 else line)
    col = orange if j == len(cases) - 1 else teal
    label(49, y - 14, name, 9.1, ink)
    label(203, y - 14, str(int(r.n)), 9.2)
    label(477, y - 14, f"{r.p_negative:.1%}", 9.5, col, "Helvetica-Bold")
    box(X(r.lo), y - 11.7, X(r.hi) - X(r.lo), 1.4, col)
    c.setFillColor(HexColor(col))
    c.circle(X(r["median"]), y - 11, 3.4, stroke=0, fill=1)
    y -= 22
for v in [0.2, 0.5, 1, 2, 5]:
    label(X(v) - 4, y - 13, str(v), 8.5, gray)
y -= 27
p(
    "<b>Source dependence is large.</b> All giants enter via Dai et al. The other source supplies 13 low-mass systems. Changing the preferred source for six overlapping hosts moves the probability from 48% to 73%. Restricting the sample to Dai et al. raises it to 92%. All intervals include unity."
)
p(
    "<b>Angular errors are approximate.</b> The 15 Dai-only entries use rounded figure labels and an assumed 5° error. Using 2°, 10° or 15° gives split probabilities of 57%, 53% or 76%. Treating eccentricities as uncertain with truncated normal errors gives 51%."
)
p(
    "<b>Influence checks.</b> Removing one host at a time gives 34% to 61% for a narrower giant distribution. Removing WASP-81, WASP-34 and WASP-67 together gives 93%. They were chosen for their large tilts, so this last comparison is a diagnostic only."
)
h("Continuous mass within the period overlap")
p(
    "Among 12 singles with nominal masses and P up to 10 days, the per-decade ratio is 0.70 [0.24, 2.18] and P(alpha &lt; 0) is 78.7%. Across 22 single-host deletions in the full mass sample this probability ranges from 72.7% to 89.0%. Adding a source indicator gives 92.5%, with a 95% interval of 0.27 to 1.28 for the ratio.",
    10.4,
)
page(5, "05     /     INPUT LEDGER", "Data coverage for all 49 systems")
p(
    "RV and H give the numbers of RVs and Hipparcos abscissae used in a fit. A dash means no fit. The last column gives the angle source. No host has new Gaia epoch measurements in this run.",
    10,
)
labels = {
    "screen": "Fit",
    "boundary or convergence": "Limit",
    "partial orbit": "Partial",
    "no RV input": "No RV",
    "short arc": "Short",
    "unseeded or sparse": "No seed",
}
top = y
for side in range(2):
    x = 43 + 259 * side
    y = top
    for j, host in enumerate(["Host"] + list(obs.index[side * 25 : (side + 1) * 25])):
        if j:
            r = obs.loc[host]
            f = pd.notna(r.P_days)
            row = [
                host,
                str(int(r.nrv)) if f else "-",
                str(int(r.nhip)) if r.nhip else "-",
                labels[r.status],
                inp.loc[host, "source"] if host in inp.index else "-",
            ]
        else:
            row = ["Host", "RV", "H", "Orbit", "Src"]
        y -= 19.2
        box(x, y, 250, 19.2, ink if not j else [light, pale][j % 2])
        for k, (dx, t) in enumerate(zip([6, 93, 126, 154, 222], row)):
            color = "#FFFFFF" if not j else (teal if k == 4 and t != "-" else ink)
            label(
                x + dx,
                y + 6,
                t,
                8.6,
                color,
                "Helvetica-Bold" if (not j or k == 4) else "Helvetica",
            )
y = top - 26 * 19.2 - 13
p(
    "<b>Fit</b> means the screen passed. <b>Partial</b> means less than one reference orbit, <b>Limit</b> a boundary or convergence flag, and <b>Short</b> less than 0.35 cycles. <b>No RV</b> means no accepted local RV input under the canonical name. <b>No seed</b> means no adopted search period. A missing local input says nothing about data availability elsewhere.",
    9.7,
)
p(
    "<b>M</b> uses Masuda Table 1 (13). <b>D</b> uses Dai et al. Figure 1 for 15 additional hosts. <b>X</b> uses Xiao et al. Table E1 for six more systems in a separate sensitivity test. The remaining 15 hosts have no adopted angular likelihood. The public CSV tables give identifiers and numerical inputs.",
    9.7,
    gray,
)
page(6, "06     /     REPRODUCIBILITY", "What would make the test decisive?")
p(
    "<b>First priority is to measure comparable systems in both mass groups.</b> The mass trend is poorly identified among compact multis. Within singles, several of the longest periods occur only in the giant group. A larger catalogue alone will not fix this imbalance.",
    11.4,
)
h("From the present screen to a joint analysis")
for num, title, body in [
    (
        "1",
        "Verify the epoch data",
        "Confirm the unique DR3 to DR4 crossmatch for each target, including aliases and possible blends. Retrieve AF along-scan data and check time scales, parallax factors, colour and transit covariance. Validate pi Men and HD 50554 first, then the three high-tilt WASP systems.",
    ),
    (
        "2",
        "Carry orbit uncertainty into the hierarchy",
        "Tie Hipparcos and Gaia reference frames, model perspective acceleration and fit instrument noise. Allow additional companions, aliases and alternate nodes. Integrate the joint posterior in e and inclination after dividing out the interim prior. Handle missing Hipparcos explicitly.",
    ),
    (
        "3",
        "Model the sample selection",
        "Use the parent transit list and injection recovery through the Gaia and RV cuts. Model mass errors, radius-only objects, stellar contamination and transit multiplicity. Compare the mass and null models over the shared period range and test a distinct high-tilt component.",
    ),
]:
    h(num + "    " + title)
    p(body, 10.3)
h("Input choices and reproducibility")
p(
    "We use the innermost transiting planet. Six radius or upper-limit cases enter only the extended split. Strict transit multiplicity removes the extra candidate in TIC 390586021 and the RV companion of HD 73344 from the multi count. Mass errors are held fixed.",
    10.2,
)
p(
    "Tables and code reproduce this report. Orbit fits require the original archive. A separate DR4 file tested the converter. Three-instrument recovery used synthetic data only.",
    10.2,
)
p(
    "Additional inner masses in Earth units come from WASP-132 c (6.26, arXiv 2406.15986), TOI-1533 b (28.1, arXiv 2606.30799) and TOI-756 b (9.8, arXiv 2510.14927). HD 50554 c and HD 73344 b have only upper bounds in the adopted sources.",
    9.3,
    gray,
)
h("Sources and data credits")
for title, url in [
    (
        "[1] Xiao et al. 2026, ApJL 1009, L6. Tables A1 and E1, Section 5.",
        "https://doi.org/10.3847/2041-8213/aea15e",
    ),
    (
        "[2] Masuda 2026, arXiv 2612.07913. Tables 1 and 2.",
        "https://arxiv.org/abs/2612.07913",
    ),
    (
        "[3] Dai, Wang and Li 2026, arXiv 2612.10883. Figure 1.",
        "https://arxiv.org/abs/2612.10883",
    ),
    (
        "[4] Heidari et al. 2025. TOI-2295 and TOI-2537, Table 7.",
        "https://www.aanda.org/articles/aa/pdf/2025/02/aa51519-24.pdf",
    ),
    (
        "Code, tables and run instructions on GitHub",
        "https://github.com/phillippro/gaia-dr4-mutual-inclinations",
    ),
]:
    label(43, y - 10, title, 9.6, teal)
    c.linkURL(url, (43, y - 13, 529, y + 1), relative=0)
    y -= 16
y -= 7
p(
    "Data sources include ESA Gaia and DPAC, the Hipparcos new reduction, the NASA Exoplanet Archive, NASA Science, The Extrasolar Planets Encyclopaedia and archived RV time series. The 49-host compilation is a literature union with heterogeneous selection.",
    9.3,
    gray,
)
print(6, round(y))
c.save()
