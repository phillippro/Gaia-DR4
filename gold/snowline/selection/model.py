"""Integrate population models against the fitted, selected period response."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.special import ndtr, expit

from audit import P0, frame, observed, checked, require, log_radius

PERIOD_EDGES = np.array([450.0, 800.0, 1000.0, 1200.0, 1400.0, 1600.0, 1800.0, 2100.0])
NBIN = len(PERIOD_EDGES) + 1
HALF = (0, 1, 3, 5, 6, 10)
A1400 = (1400 / 365.25) ** (2.0 / 3.0)
CENTRES = (1.75, 2.05, 2.25, A1400, 2.70, 3.05, 3.45, 3.90)
WIDTHS = (0.045, 0.075, 0.12)
STRENGTHS = (0.5, 1.0, 2.0, 4.0, 8.0, 32.0)
SLOPES = {
    "radius": 0.0,
    "period": 1.0 / 3.0,
    "shallow": 2.0 / 3.0,
    "linear": 1.0,
    "four_thirds": 4.0 / 3.0,
    "five_thirds": 5.0 / 3.0,
    "quadratic": 2.0,
}
BASELINES = ("flat", "rising", "falling", "turnover")
NAMES = (
    "smooth",
    "period",
    "radius",
    "shallow",
    "linear",
    "four_thirds",
    "five_thirds",
    "quadratic",
)
NULLS = ("smooth", "period", "radius")
MOVING = NAMES[3:]


@dataclass(frozen=True)
class Law:
    name: str
    family: str = "smooth"
    centre: float = 2.7
    width: float = 0.075
    strength: float = 0.0
    trend: str = "flat"
    prior: str = "standard"


# Orientation, cadence, outcome and orbital error are fixed for every
# comparison of laws on a given injection. The likelihood never cuts on truth.
NULL_LAWS = (
    Law("flat"),
    Law("rising", trend="rising"),
    Law("falling", trend="falling"),
    Law("turnover", trend="turnover"),
    Law("period_1400_x2", "period", A1400, strength=1),
    Law("period_1400_x5", "period", A1400, strength=4),
    Law("period_nominal_x2", "period", strength=1),
    Law("period_nominal_x5", "period", strength=4),
    Law("radius_x2", "radius", strength=1),
    Law("radius_x5", "radius", strength=4),
)
SIGNALS = (
    Law("linear_x1.5", "linear", strength=0.5),
    Law("linear_x2", "linear", strength=1),
    Law("linear_x3", "linear", strength=2),
    Law("linear_x5", "linear", strength=4),
    Law("linear_x9", "linear", strength=8),
    Law("linear_peak_only", "linear", strength=np.inf),
    Law("quadratic_x5", "quadratic", strength=4),
)
STRESS = (
    Law("flat_knee", prior="knee"),
    Law("period_1400_knee", "period", A1400, strength=1, prior="knee"),
    Law("linear_x2_knee", "linear", strength=1, prior="knee"),
    Law("linear_x5_knee", "linear", strength=4, prior="knee"),
    Law("flat_e", prior="ecc"),
    Law("linear_x2_e", "linear", strength=1, prior="ecc"),
    Law("flat_joint", prior="joint"),
    Law("linear_x2_joint", "linear", strength=1, prior="joint"),
    Law("flat_main", prior="main"),
    Law("linear_x2_main", "linear", strength=1, prior="main"),
    Law("linear_narrow", "linear", width=0.045, strength=1),
    Law("linear_wide", "linear", width=0.12, strength=1),
    Law("period_peak_only", "period", A1400, strength=np.inf),
    Law("radius_peak_only", "radius", strength=np.inf),
)
LAWS = NULL_LAWS + SIGNALS + STRESS
LAW = {x.name: x for x in LAWS}


def split_codes(x, split):
    base = np.searchsorted([0.8, 1.0], x.host_msun.to_numpy(), side="right")
    if not split:
        return base
    # Freeze reference thresholds using the full host lists before splitting.
    return 2 * base + (x.sensitivity.to_numpy() > x.sensitivity_ref.to_numpy()).astype(int)


def host_medians():
    h = frame()
    return h.groupby(["design", "group"]).sensitivity.median()


def attach_strata(x, design, split=False):
    z = x.copy()
    if split:
        med = host_medians().loc[design]
        z["sensitivity_ref"] = z.group.map(med)
    z["stratum"] = split_codes(z, split)
    z["half"] = (z.donor_id.to_numpy(dtype=np.int64) >> 59).astype(int)
    z["half"] = np.where(np.isin(z.half, HALF), 0, 1)
    return z


def observed_counts(split):
    obs = attach_strata(observed(), "target", split)
    n = 6 if split else 3
    codes = NBIN * obs.stratum.to_numpy() + np.searchsorted(PERIOD_EDGES, obs.days, side="right")
    return np.bincount(codes, minlength=n * NBIN).reshape(n, NBIN)


def selected(profile, noise="synthetic", cut="zero", split=False, folder=None, partial=False):
    a = checked(
        profile,
        partial=partial,
        mass="corrected" if cut == "corrected" else "archive",
        **({} if folder is None else {"directory": folder})
    )
    keep = a.injected & a.noise.eq(noise) & a.admitted & a.fit_mass
    if cut in ("zero", "corrected"):
        keep &= a.zero
    elif cut == "keep4":
        keep &= a.bits.isin((0, 4))
    elif cut != "all":
        raise ValueError("Unknown flag selection")
    cols = (
        "star block trial host_msun distance_pc group true_mj true_days true_e fit_mj "
        "period_days eccentricity bits donor_id sky source_id area err sensitivity fit_band"
    ).split()
    z = a.loc[keep, cols].copy()
    require(len(z) > 0, "Empty response")
    return attach_strata(z, "target" if profile == "twins" else profile, split)


def nuisance(mass, host, e, prior):
    """Fixed alternative weights, not an occurrence model measured from the candidates."""
    w = np.ones(len(mass))
    if prior == "main":
        return ((mass >= 5.0) & (mass < 20.0)).astype(float)
    if prior in ("knee", "joint"):
        # Illustrative smooth fall-off motivated by Chachan, Blunt & Fortney.
        # The shape and width are our sensitivity test, not their inferred law.
        knee = 6.0 * host ** 1.25
        f = lambda x: np.log(x) - 0.5 * np.log(1.0 + (x / knee) ** 2)
        w *= np.log(25) / (f(50.0) - f(2.0)) / (1.0 + (mass / knee) ** 2)
    if prior in ("ecc", "joint"):
        # Reapply the earlier working mixture as a stress test only. Its fit
        # was on detected objects, so it is not an intrinsic eccentricity prior.
        # Freeze the mixture weight outside the calibrated mass range.
        sr, mu, sg, b0, b1 = (
            0.247378800426238,
            0.515599026785277,
            0.127538341641488,
            -0.389959958694219,
            1.15136551583992,
        )
        h = expit(b0 + b1 * np.log2(np.clip(mass, 0.8, 23.0) / 6.0))
        ray = (e / sr ** 2) * np.exp(-0.5 * (e / sr) ** 2)
        gauss = np.exp(-0.5 * ((e - mu) / sg) ** 2) / (np.sqrt(2 * np.pi) * sg)
        cr = 1.0 - np.exp(-0.5 * (0.9 / sr) ** 2)
        cg = ndtr((0.9 - mu) / sg) - ndtr(-mu / sg)
        cr1 = 1.0 - np.exp(-0.5 * (1.0 / sr) ** 2)
        cg1 = ndtr((1.0 - mu) / sg) - ndtr(-mu / sg)
        w *= 0.9 * ((1.0 - h) * ray / cr1 + h * gauss / cg1) / ((1.0 - h) * cr / cr1 + h * cg / cg1)
    if prior not in ("standard", "knee", "ecc", "joint"):
        raise ValueError(prior)
    return w


def trend(p, name):
    if name == "flat":
        return np.ones_like(p)
    if name == "rising":
        return (p / P0) ** 0.6
    if name == "falling":
        return (p / P0) ** (-0.6)
    if name == "turnover":
        return np.exp(-0.5 * (np.log10(p / 1400.0) / 0.45) ** 2)
    raise ValueError(name)


class Response:
    """Conditional intensity in each fitted bin from importance-weighted native trials."""

    def __init__(self, d, n=3, prior="standard"):
        self.n = n
        self.nbins = NBIN
        self.host = d.host_msun.to_numpy()
        self.m = d.true_mj.to_numpy()
        self.e = d.true_e.to_numpy()
        self.p = d.true_days.to_numpy()
        self.group = d.stratum.to_numpy(dtype=int)
        self.fitted = d.period_days.to_numpy()
        self.bins = np.searchsorted(PERIOD_EDGES, self.fitted, side="right")
        self.code = self.group * NBIN + self.bins
        require(
            np.array_equal(np.unique(self.group), np.arange(n)), "Unpopulated observing stratum"
        )
        self.logP = (2.0 / 3.0) * np.log10(self.p / P0)
        self.logA = log_radius(self.p, self.host, self.m)
        self.logM = np.log10(self.host)
        self.area = d.area.to_numpy()
        self.prior = prior
        self.weights = self.area * nuisance(self.m, self.host, self.e, prior)
        self.coords = {k: self.coordinate(k) for k in SLOPES}

    def coordinate(self, k):
        if k == "period":
            return self.logP
        return self.logA - SLOPES[k] * self.logM

    def weight(self, law):
        base = self.area * nuisance(self.m, self.host, self.e, law.prior) * trend(self.p, law.trend)
        if law.family == "smooth":
            return base
        center = np.log10(law.centre / 2.7)
        f = np.exp(-0.5 * ((self.coords[law.family] - center) / law.width) ** 2)
        return base * f if np.isinf(law.strength) else base * (1.0 + law.strength * f)

    def projection(self, w):
        return np.bincount(self.code, w, minlength=self.n * self.nbins).reshape(self.n, self.nbins)

    def prob(self, law):
        w = self.weight(law)
        a = self.projection(w)
        require((a.sum(axis=1) > 0).all(), "No held-out weight in a stratum")
        return a / a.sum(axis=1, keepdims=True)

    def effective(self, law):
        w = self.weight(law)
        return self.projection(w).sum(axis=1) ** 2 / self.projection(w * w).sum(axis=1)


def grid(response, half_count=0.5):
    """Build the model bank once per training fold. Smooth only the training histograms."""
    meta = []
    probs = []
    wts = np.array(STRENGTHS)[:, None, None]

    def push(hist, sumsq):
        # Half an effective draw per bin keeps sparse bins finite. Compute
        # Kish size for each shape in each host stratum, not for the survey.
        total = hist.sum(axis=-1, keepdims=True)
        eff = total ** 2 / sumsq
        p = (hist / total * eff + half_count) / (eff + response.nbins * half_count)
        probs.append(p.reshape(len(p), -1))

    for curve in BASELINES:
        w = response.weights * trend(response.p, curve)
        h0 = response.projection(w)
        s0 = response.projection(w * w).sum(axis=1, keepdims=True)
        push(h0[None, :, :], s0[None, :, :])
        meta.append(("smooth", np.nan, np.nan, 0.0, curve))
        for family, x in response.coords.items():
            for centre in CENTRES:
                dx = x - np.log10(centre / 2.7)
                for width in WIDTHS:
                    peak = w * np.exp(-0.5 * (dx / width) ** 2)
                    g = response.projection(peak)
                    s1 = response.projection(peak * w).sum(axis=1, keepdims=True)
                    s2 = response.projection(peak * peak).sum(axis=1, keepdims=True)
                    push(h0 + wts * g, s0 + 2 * wts * s1 + wts ** 2 * s2)
                    meta.extend((family, centre, width, b, curve) for b in STRENGTHS)
    p = np.vstack(probs)
    require(
        np.all(p > 0) and np.allclose(p.reshape(-1, response.n, response.nbins).sum(-1), 1.0),
        "Invalid training law",
    )
    m = pd.DataFrame(meta, columns=["family", "centre", "width", "strength", "trend"])
    require(len(p) == len(m), "Model labels misaligned")
    return m, p


def draw_surveys(rng, prob, sizes, replicates):
    return np.hstack([rng.multinomial(int(n), p, size=replicates) for n, p in zip(sizes, prob)])
