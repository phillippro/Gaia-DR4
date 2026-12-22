"""Rebuild the English research note for the giant-pair and Solar System study."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase.pdfmetrics import stringWidth
import pandas as pd
import numpy as np

file = "Gaia_DR4_Mutual_Inclinations.pdf"
c = Canvas(file, pagesize=(595, 842), invariant=1)
c.setTitle("How unusual is the Jupiter-Saturn alignment?")
c.setAuthor("Gaia DR4 mutual inclinations project")
ink = "#132F47"
teal = "#006E69"
gray = "#445E72"
orange = "#AF4927"
pale = "#E7F3F1"
light = "#F2F6F9"
line = "#C2D6DB"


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
    label(43, 742, title, 23.5, ink, "Times-Bold")
    y = 718
    box(43, 48, 509, 1, line)
    label(43, 30, "RESEARCH NOTE     /     22 DECEMBER 2026", 8, gray)
    label(511, 30, "0%d   /   07" % i, 9, teal)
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


from solar_population import cdf, published
from solar_recovery import THETA

pub = published()
pop = pd.read_csv("common_models.csv")
res = pd.read_csv("recovery.csv")
base = res[res["mode"] == "base"]
b5 = base.iloc[0]
cad = pd.read_csv("cadences.csv")
ori = pd.read_csv("orientations.csv")
pos = pd.read_csv("positive_control.csv")
assert len(base) == 6 and b5.pc == 5 and b5.n == 2048
assert cad.nhip.sum() == 860 and cad.ngaia.sum() == 544 and cad.nrv.sum() == 931
assert round(b5.tilt_p * b5.n) == 90 and round(b5.flat_p * b5.n) == 91
assert round(THETA, 5) == 1.25187


def models(key="KHL", prior="flat", tail="normal"):
    return pop[
        (pop["sample"] == key) & (pop["prior"] == prior) & (pop["tail"] == tail)
    ].set_index("model")


def rule(x1, y1, x2, y2, col=line, w=0.55):
    c.setLineWidth(w)
    c.setStrokeColor(HexColor(col))
    c.line(x1, y1, x2, y2)


def cdf_plot():
    global y
    colors = [teal, orange, "#455A9D"]
    t = np.linspace(0, 20, 301)
    lines = [
        0.71 * cdf("Rayleigh", t, 1.7) + 0.29 * cdf("Rayleigh", t, 20.3),
        cdf("Gaussian", t, 15),
        cdf("Fisher", t, 9.6),
    ]
    left = 81
    w = 456
    bot = y - 171
    for i, txt in enumerate(
        ["H    Two Rayleigh scales", "L    Half-normal", "K    Fisher"]
    ):
        u = [75, 260, 417][i]
        rule(u, y - 6, u + 17, y - 6, colors[i], 2.6)
        label(u + 23, y - 9, txt, 9.5, colors[i], "Helvetica-Bold")
    for j in [0, 0.25, 0.5, 0.75, 1]:
        a = bot + 133 * j
        rule(left, a, left + w, a)
        label(45, a - 3, f"{j:.0%}", 8.3, gray)
    for j in range(0, 21, 5):
        label(left + w * j / 20 - 4, bot - 13, str(j) + "°", 8.8, gray)
    x = left + w * 1.25 / 20
    c.setDash(2, 2)
    rule(x, bot, x, bot + 133, gray, 1)
    c.setDash()
    label(x + 6, bot + 120, "Jupiter and Saturn   1.25°", 8.7, gray)
    for color, v in zip(colors, lines):
        path = c.beginPath()
        path.moveTo(left, bot)
        for a, b in zip(t, v):
            path.lineTo(left + a * w / 20, bot + 133 * b)
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(2.1)
        c.drawPath(path)
        c.setFillColor(HexColor(color))
        c.circle(x, bot + 133 * np.interp(1.25, t, v), 2.65, stroke=0, fill=1)
    label(
        208, bot - 29, "Upper limit on mutual inclination", 9.2, gray, "Helvetica-Bold"
    )
    y = bot - 40


page(
    1,
    "01     /     SOLAR SYSTEM BENCHMARK",
    "How unusual is the Jupiter-Saturn alignment?",
)
p(
    "<b>Current Gaia DR4 studies do not establish that the Solar System is exceptional.</b> The same published sample can put Jupiter and Saturn near the first percentile or far above it. The decisive uncertainty is the shape of the distribution within a few degrees of exact alignment.",
    11.7,
)
h("Fraction of giant-planet pairs below a given tilt")
cdf_plot()
p(
    "Curves use the reported central parameters from Handley et al. (H), Lammers et al. (L) and Kalinowski &amp; Albrecht (K). They illustrate the fitted distributions. The authors did not each measure a frequency at 1.25°.",
    9.6,
    gray,
)
table(
    ["Threshold|H   Double Rayleigh|L   Half-normal|K   Fisher|H / K"]
    + [
        f"{r.degrees:g}°|{r.H:.2%}|{r.L:.2%}|{r.K:.2%}|{r.H/r.K:.2f}x"
        for r in pub.itertuples()
        if r.degrees in [1.25, 5, 15, 20]
    ],
    [52, 140, 273, 391, 482],
    22,
)
h("Could an external observer recognize our own pair?")
p(
    "For a Sun at 5 pc, a joint Hipparcos, Gaia DR4 and RV test rejected exact alignment in <b>90 of 2,048</b> trials with the real tilt and <b>91 of 2,048</b> coplanar controls. Moving the Sun out to 100 pc offered no reliable separation. Even the periods and phases were supplied to the fit."
)
call(
    "What the comparison measures",
    "The target is the 3D angle between two orbital angular momenta. The denominator is selected giant-planet pairs. The frequency of entire eight-planet systems requires a different experiment.",
)
p(
    "Reading guide      2-3   Population models        4-6   Solar injections and controls        7   Sources and checks",
    9,
    gray,
)

page(2, "02     /     COMPARING THE PAPERS", "Where the factor of twenty comes from")
p(
    "Let F(t) be the probability that a selected pair has a mutual inclination at most t, on 0° to 180°. Substituting each paper's central hyperparameters into its cumulative distribution gives a comparable statistic. Nonlinear transformations of marginal medians need not equal a posterior median of F."
)
h("Hold the observations fixed within each publication")
r = pub.iloc[0]
table(
    [
        "Study|Reported model|Scale(s) in degrees|F(1.25°)",
        "H   14 hosts|Two Rayleigh components|1.7 and 20.3, weight 0.71|%.2f%%"
        % (100 * r.H),
        "H   same data|Single Rayleigh|8.1|%.2f%%" % (100 * r.H_single),
        "L   34 hosts|Half-normal|15|%.2f%%" % (100 * r.L),
        "L   same data|Single Rayleigh|About 10|%.2f%%" % (100 * r.L_Rayleigh_approx),
        "K   39 hosts|Fisher|9.6|%.2f%%" % (100 * r.K),
        "K   same data|Half-normal|15.2|%.2f%%" % (100 * r.K_Gaussian),
    ],
    [51, 157, 313, 479],
    23,
)
p(
    "<b>H alone changes by a factor of 14.3.</b> The narrow component supplies almost all the probability below 1.25°. With the single Rayleigh fit the gap from K shrinks to a factor of 1.40. K's half-normal fit gives 6.55%, close to L's 6.64%. These comparisons isolate a model change within each sample. Several such changes can account for the gap."
)
p(
    "Near alignment, a smooth density of poles on a sphere gives an angular density proportional to sin(t). The Fisher and single Rayleigh cumulative probabilities therefore grow roughly as t². A half-normal in the angle has finite density at zero and its cumulative probability starts linearly. A narrow Rayleigh component also rises rapidly at 1.25°."
)
h("The surveys selected different systems")
p(
    "<b>H</b> retained California Legacy Survey pairs with fitted angular uncertainty below 20°. Its 16 measurements include three GJ 876 pairs. The population analysis removed one correlated pair. H preferred its double Rayleigh over a single Rayleigh by 3.8 in log evidence."
)
p(
    "<b>L</b> required a predicted precision better than 40° using a DR3 noise model and RV coverage of the outer orbit. L favored the half-normal over a Rayleigh by a Bayes factor of about 100. The longest of our eight RV templates spans only 20.35 yr, short of Saturn's orbit."
)
p(
    "<b>K</b> started with predicted uncertainty below 1 rad and removed fits above 0.5 rad. Hipparcos contributed to 23 of 39 solutions. K found no preference for its alternative models. The papers share observations, so multiplying their population posteriors would double count evidence."
)
p(
    "Sources    H Tables 2-3 and Section VI   /   L Sections II and V and Fig. 4   /   K Sections 4 and 6 and Fig. 3",
    9,
    gray,
)

page(3, "03     /     COMMON ANALYSIS", "A comparison on the same 44 hosts")
p(
    "The three lists share 12 hosts. Pairwise overlaps are 13 for H-L, 13 for H-K and 29 for L-K. We retain one estimate per star, using GJ 876 b-c and matching by host where planet labels are absent. The main sequence takes K first for its coverage, then H and L, giving 39 + 1 + 4 systems."
)
h("Inferred fraction at or below 1.25°")
a = models()
rows = ["Population family|Median|Central 95% interval|Scale|d ln Z"]
for k, name in [
    ("Fisher", "Fisher"),
    ("Rayleigh", "Rayleigh"),
    ("Gaussian", "Half-normal"),
    ("Mixture", "Two Rayleigh scales"),
]:
    r = a.loc[k]
    s = f"{r.width50:.2f}°" if pd.notna(r.width50) else "Two scales"
    rows.append(f"{name}|{r.F50:.2%}|{r.F025:.2%} to {r.F975:.2%}|{s}|{r.dlnZ:+.2f}")
table(rows, [51, 194, 267, 406, 495], 23)
p(
    "These are approximate Bayesian intervals conditional on each family and the selected systems. Log evidence is relative to Fisher within this reconstruction. The half-normal fits well here, but evidence from smooth summary fits cannot settle the different model rankings in the papers.",
    9.8,
    gray,
)
h("How stable is the low-angle tail?")
rows = ["Change to the analysis|N|Fisher|Half-normal|Mixture"]
for name, k, t, pr in [
    ("Same 12 hosts, H summaries", "H_common", "normal", "flat"),
    ("Same 12 hosts, L summaries", "L_common", "normal", "flat"),
    ("Same 12 hosts, K summaries", "K_common", "normal", "flat"),
    ("H first, then L and K", "HLK", "normal", "flat"),
    ("L first, then K and H", "LKH", "normal", "flat"),
    ("Log-uniform widths", "KHL", "normal", "log"),
    ("Student t likelihood, 4 df", "KHL", "t4", "flat"),
    ("Remove four near 2 to 1", "KHL_nores", "normal", "flat"),
    ("Omit three poor reconstructions", "KHL_audit", "normal", "flat"),
]:
    m = models(k, pr, t)
    rows.append(
        f"{name}|{m.n.iloc[0]}|"
        + "|".join(f'{m.loc[j,"F50"]:.2%}' for j in ["Fisher", "Gaussian", "Mixture"])
    )
table(rows, [51, 254, 303, 376, 485], 20.4)
p(
    "<b>Sample composition also matters.</b> Using the same mixture and priors, H's 14 hosts give a median of 22.88% and K's 39 give 1.45%. Removing GJ 876, HD 82943, HD 128311 and HD 37124 from the union lowers the mixture median to 0.84%. Their proximity to the 2 to 1 resonance motivates a separate analysis of nonresonant pairs."
)
p(
    "We approximate individual likelihoods from three quantiles. No orbit chains or survey selection corrections enter these numbers. Full details and failure checks are on page 7.",
    9.8,
    gray,
)
page(4, "04     /     FORWARD MODEL", "Observing the Sun from six distances")
p(
    "We transplanted the Solar System into eight observed schedules. Hipparcos-2 abscissa times and directions, Gaia DR4 along-scan epochs, scan angles, parallax factors, formal errors and RV instrument schedules come from the archived targets below. All celestial signals and noise realizations are simulated."
)
h("Observed sampling retained after quality cuts")
rows = ["Template|Hip-2|Gaia CCDs|Transits|RVs|RV years|Gaia error"]
for r in cad.itertuples():
    rows.append(
        f"{r.host}|{r.nhip}|{r.nccd}|{r.ngaia}|{r.nrv}|{r.rv_years:.2f}|{1000*r.gaia_formal_mas:.1f}"
    )
rows.append("Total|860|4,782|544|931| | ")
table(rows, [51, 145, 200, 279, 348, 396, 473], 20.8)
p(
    "The final column gives the median formal error per Gaia transit in microarcseconds. We average valid AGIS-used CCDs within a transit. The eight schedules are independent of the 44-host population comparison.",
    9.5,
    gray,
)
h("Two planets for the test and eight for the stress check")
p(
    f"JPL J2000 elements give <b>{THETA:.6f}°</b> between the orbital poles. The 0° and 10° controls rotate Saturn's orbital frame about the intersection of the two planes. We shift the initial mean anomalies by 0, 7, 17 or 26 yr and apply 128 isotropic 3D rotations per phase and template. Distance takes values of 5, 10, 20, 30, 50 and 100 pc."
)
p(
    "For the two-planet signal we use Keplerian stellar reflex positions and line-of-sight velocities. The eight-planet injection uses REBOUND IAS15 with a barycentric Sun. We treat approximate mean elements as initial osculating elements, with the Earth-Moon barycentre as one body. The recovery model still fits only Jupiter and Saturn."
)
h("What the noise model assumes")
p(
    "Independent Gaussian errors add floors of 2.16 mas for Hipparcos, 0.05 mas per Gaia transit and 1 m/s for RV in quadrature with formal errors. A joint linear fit absorbs two sky positions, two proper motions, parallax, a Gaia colour coefficient and one offset per RV data set. Noise-weighted QR compression preserves signal distances and likelihood differences."
)
p(
    "<b>Scope.</b> We hold errors and cadence fixed with distance. These eight sky locations do not reproduce the magnitude response of a solar twin, bright-star saturation, correlated calibration errors, stellar activity or survey completeness. We did not add artificial orbits to measured residuals.",
    10,
    gray,
)

page(
    5, "05     /     INJECTION AND RECOVERY", "The 1.25° signal tracks the false alarms"
)
p(
    "<b>Detection means rejecting a common prograde orbital pole.</b> We compare the reduction in chi-square when each planet can have its own pole. At each distance we calibrate the threshold on 2,048 coplanar trials at the 95th percentile, then evaluate 2,048 held-out cases per injection. A useful measurement should reject exact alignment well above this background."
)
h("Held-out rejection rates for the same directions and noise")
rows = ["Distance|0° control|1.252°|10°|Eight planets|Changed|Within 1°"]
for r in base.itertuples():
    rows.append(
        f"{r.pc} pc|{r.flat_p:.2%}|{r.tilt_p:.2%}|{r.wide_p:.2%}|{r.eight_p:.2%}|{r.gain+r.loss}|{r.tilt_hit:.2%}"
    )
table(rows, [51, 128, 200, 265, 321, 411, 481], 23)
p(
    "Changed counts the paired trials that switched decision between 0° and 1.252°. Within 1° gives the fraction whose best-fit tilt lies within 1° of 1.252°. The eight-planet column measures rejection under a mismatched two-planet fit. It cannot identify which body caused a rejection.",
    9.6,
    gray,
)
p(
    "At 5 pc a single pair gained a detection and two lost one. At all six distances the absolute difference in rates stayed below 0.15 percentage points. A single 5% rate has a Monte Carlo standard error near 0.48 percentage points for a fixed threshold. The paired design controls most of this fluctuation."
)
h("How viewing angle affects recovery at 5 pc")
rows = ["Viewing direction|Absolute cos i|Tests|0° control|1.252°|Median D"]
for desc, r in zip(
    ["Near edge-on", "Intermediate", "Near face-on"], ori[ori.pc == 5].itertuples()
):
    rows.append(
        f"{desc}|{r.cos_min:.2f} to {r.cos_max:.2f}|{r.n}|{r.flat_p:.2%}|{r.tilt_p:.2%}|{r.near50:.3f}"
    )
table(rows, [51, 168, 272, 334, 413, 480], 22)
p(
    "The angle i is Jupiter's inclination to the sky plane. Each bin has its own calibration. D is the distance to a refitted coplanar signal in noise units (page 6). No bin separates the two populations. The most informative individual schedule by median fixed-model distance is HD 216437.",
    9.8,
    gray,
)
call(
    "Why a best-fit angle can mislead",
    "At 5 pc, the median fitted angle is about 66° for both 0° and 1.252° inputs. Weak constraints allow very different poles to fit the same noise. A positive angle on its own provides little evidence.",
)

page(6, "06     /     IDENTIFIABILITY", "How closely can a flat system mimic ours?")
p(
    "For each noise-free tilted signal we fit a second, exactly coplanar system. <b>D</b> is the Euclidean distance between their predicted data after division by the errors and removal of the linear nuisance terms. Even an imperfect fit supplies one feasible competitor. A better optimizer could find a still closer one."
)
p(
    "For two fully specified Gaussian signals at distance D, the optimal test at a 5% false-alarm rate has power equal to the standard normal CDF at D minus 1.645. It needs D = 2.49 for 80% power. This is a pointwise diagnostic. The rejection test on page 5 instead calibrates a single threshold over many geometries."
)
h("At 5 pc the coplanar alternative fits almost as well")
rows = ["Experiment|D fixed|D refit|95th D refit|0° control|1.252°"]
for name, r in zip(
    ["Baseline", "Omit Hipparcos", "Gaia floor 0.10 mas", "Add 40 years of RV"],
    res[res.pc == 5].itertuples(),
):
    rows.append(
        f"{name}|{r.sep50:.3f}|{r.near50:.3f}|{r.near95:.3f}|{r.flat_p:.2%}|{r.tilt_p:.2%}"
    )
table(rows, [51, 197, 263, 331, 414, 491], 23)
p(
    "D fixed compares matched configurations where only Saturn's tilt changes. D refit allows the common pole, periapses and both amplitudes to move. The first two D columns are medians. The 95th percentile describes variation over the held-out directions, phases and templates.",
    9.6,
    gray,
)
p(
    "At 5 pc, even the largest baseline refitted D among 2,048 trials is only 0.142. Removing Hipparcos cuts the median from 0.019 to 0.0018. The long time baseline helps constrain curvature, but at 5 pc Saturn's roughly 0.55 mas stellar reflex orbit changes by only about 12 microarcseconds at a 1.25° rotation before fitting nuisance parameters."
)
p(
    "The extra RV series uses 480 ideal monthly visits at 0.3 m/s over 40 years with an independent offset. It helps when all other parameters are known. Free amplitudes absorb much of the change in projected speed, and RV alone does not measure the sky node."
)
h("Positive control with artificially small errors")
rows = ["All errors divided by|0° control|1.252°|Median fitted tilt|Within 1°"]
for r in pos.itertuples():
    rows.append(
        f"{r.error_divisor:,}|{r.flat_p:.2%}|{r.tilt_p:.2%}|{r.tilt_median:.3f}°|{r.tilt_hit:.2%}"
    )
table(rows, [51, 192, 273, 350, 482], 21.6)
p(
    "This numerical check reduces every channel's uncertainty together. It tests the estimator under high signal-to-noise conditions. It does not set an instrumental precision requirement.",
    9.8,
    gray,
)

page(7, "07     /     METHODS AND SOURCES", "What would support a rarity claim?")
call(
    "Measure the population tail with a calibrated selection function",
    "Fit the original posterior samples with a common orbit prior. Inject both flat and tilted systems into the parent target list and repeat each survey's selection, including its RV baseline requirement.",
)
h("Population likelihood and numerical checks")
p(
    "For each retained summary, we fit a two-sided normal likelihood on 0° to 180°. We multiply it by the interim density, proportional to sin(angle) for H and K or constant for L, before matching the 16th, 50th and 84th percentiles. We then integrate the likelihood against each candidate population and multiply once per host. A four-degree-of-freedom Student t shape probes tail sensitivity."
)
p(
    "For the main sample, HD 204313, HD 66428 and HD 37605 have maximum quantile probability errors above 0.03. Dropping them gives the last row on page 3. Quantiles can hide multiple modes, angle-mass correlations and restrictions from dynamics. Even small reconstruction errors can alter a narrow tail."
)
p(
    "We integrate normalized densities over 3,050 angular cells. The scale prior is uniform from 0.1° to 60° with 140 logarithmically spaced cells. For the mixture we order two independent scales and integrate a uniform weight using 26 Gauss-Legendre nodes. The Fisher concentration is the inverse squared width in radians."
)
h("Recovery is conditional on a known orbital ephemeris")
p(
    "Periods, eccentricities, mean anomalies and distance are fixed. The amplitude of each orbit can vary from 0.05 to 20 times its injected value. Both fits allow free periapses. A damped local optimizer starts near the true common geometry with 0.15 rad scatter per rotation component. The independent-pole fit starts at the fitted common pole. Each receives 40 updates. This test omits a blind planet search."
)
p(
    "The baseline and three variants total 245,760 noisy data sets, reusing geometries and pairing noise within each configuration. The positive controls add 16,384. Independent information comes from eight schedules. A survey forecast requires a larger set spanning magnitude, sky position and residual covariance.",
    10.1,
)
h("Sources and reproducibility")


def ref(url, a, b):
    global y
    label(44, y - 11, a, 9.4, teal, "Helvetica-Bold")
    c.linkURL(
        url, (43, y - 14, 43 + stringWidth(a, "Helvetica-Bold", 9.4), y + 2), relative=0
    )
    label(239, y - 11, b, 9.4, gray)
    y -= 19


ref(
    "https://arxiv.org/abs/2612.06266",
    "H   Handley et al.   2612.06266",
    "CLS-Gaia II, Tables 2 and 3",
)
ref(
    "https://arxiv.org/abs/2612.06296",
    "L   Lammers et al.   2612.06296",
    "Figure 4, Sections II and V",
)
ref(
    "https://arxiv.org/abs/2612.15394",
    "K   Kalinowski & Albrecht   2612.15394",
    "Figure 3, Sections 4 and 6",
)
ref(
    "https://ssd.jpl.nasa.gov/planets/approx_pos.html",
    "NASA / JPL   Planetary elements",
    "Table 1, J2000 reference values for 1800-2050",
)
ref(
    "https://ssd.jpl.nasa.gov/astro_par.html",
    "NASA / JPL   Mass parameters",
    "Solar and planetary system gravitational parameters",
)
ref(
    "https://github.com/phillippro/gaia-dr4-mutual-inclinations",
    "Analysis repository",
    "Scripts, input summaries, compressed designs and CSV results",
)
y -= 5
p(
    "Data credits    ESA Gaia and DPAC, Hipparcos-2, archival RV observers and JPL. The separate Mass_Study.pdf retains the earlier 49-host transit analysis. It has a different target population.",
    9.6,
    gray,
)
print(7, round(y))
c.save()
