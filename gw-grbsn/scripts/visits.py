"""Visit photometry and descriptive flare diagnostics. All times in observer days."""
from dataclasses import dataclass
from math import exp, fsum, hypot, isfinite, log, log10, sqrt
from statistics import median
from typing import Optional

ZP = {"g": 25.623715, "bp": 25.331338, "rp": 24.774657}
MIN_BASE = 8
HALF_WIDTH = 45
BRIGHTENINGS = (0, 0.25, 0.5, 1, 2)


@dataclass(frozen=True)
class Band:
    flux: float
    err: float

    def mag(self, band):
        return ZP[band] - 2.5 * log10(self.flux) if self.flux > 0 else None

    @property
    def mag_err(self):
        return 2.5 / log(10) * self.err / self.flux if self.flux > 0 else None


@dataclass(frozen=True)
class Visit:
    mjd: float
    n: int
    g: Band
    bp: Optional[Band] = None
    rp: Optional[Band] = None

    def color(self):
        if any(x is None or x.flux < 3 * x.err for x in (self.bp, self.rp)):
            return None, None
        return self.bp.mag("bp") - self.rp.mag("rp"), hypot(self.bp.mag_err, self.rp.mag_err)


@dataclass(frozen=True)
class Reference:
    flux: float
    scatter: float

    def score(self, visit, added_flux=0.0):
        return (visit.g.flux + added_flux - self.flux) / hypot(self.scatter, visit.g.err)


def combine(rows, band):
    """Average in flux space. Do not reduce formal errors for a quiet visit."""
    samples = []
    for row in rows:
        flux, err = row[band + "_flux"], row[band + "_flux_error"]
        if band != "g" and (not flux or not err):
            continue
        flux, err = float(flux), float(err)
        if not (isfinite(flux) and isfinite(err) and err > 0):
            if band == "g":
                raise ValueError("Invalid G flux or uncertainty")
            continue
        samples.append((flux, 1 / err**2))
    if not samples:
        return None
    weight = fsum(w for _, w in samples)
    mean = fsum(f * w for f, w in samples) / weight
    chi2 = fsum(w * (f - mean)**2 for f, w in samples)
    inflation = max(1, chi2 / max(1, len(samples) - 1))
    return Band(mean, sqrt(inflation / weight))


def group_visits(rows, days=1.0):
    """Anchor each visit to its first transit to prevent chaining across nights."""
    groups = []
    for row in sorted(rows, key=lambda x: float(x["mjd"])):
        t = float(row["mjd"])
        if not isfinite(t):
            raise ValueError("Invalid MJD")
        if not groups or t - float(groups[-1][0]["mjd"]) >= days:
            groups.append([])
        groups[-1].append(row)
    return [Visit(fsum(float(r["mjd"]) for r in group) / len(group), len(group),
                  *(combine(group, b) for b in ZP)) for group in groups]


def reference(visits):
    if len(visits) < MIN_BASE:
        return None
    level = median(v.g.flux for v in visits)
    mad = median(abs(v.g.flux - level) for v in visits)
    return Reference(level, max(1.4826 * mad, median(v.g.err for v in visits)))


def window(visits, peak, half_width=HALF_WIDTH):
    return [v for v in visits if abs(v.mjd - peak) <= half_width]


def describe(visits, ref, peak):
    ranked = sorted(visits, key=ref.score, reverse=True) if ref else []
    scores = [ref.score(v) for v in ranked]
    return dict(n_visits=len(visits), n_transits=sum(v.n for v in visits),
                max_score=scores[0] if scores else None,
                second_score=scores[1] if len(scores) >= 2 else None,
                max_offset_d=ranked[0].mjd - peak if ranked else None,
                n_above5=sum(s >= 5 for s in scores) if ref and visits else None)


def controls_and_injections(tid, baseline, cutoff, width, phase=0):
    """Tile pre-trigger times backwards; retain empty windows for cadence losses."""
    controls = []
    hits = {mag: [0, 0] for mag in BRIGHTENINGS}
    end = cutoff - phase
    if not baseline:
        return controls, []
    earliest = min(v.mjd for v in baseline)
    while end - 2 * HALF_WIDTH >= earliest:
        start = end - 2 * HALF_WIDTH
        center = end - HALF_WIDTH
        held = [v for v in baseline if start <= v.mjd < end]
        ref = reference([v for v in baseline if not start <= v.mjd < end])
        used = bool(ref and ref.flux > 0)
        controls.append(dict(target_id=tid, grid_shift_d=phase, center_mjd=center,
                             n_ref=len(baseline) - len(held), usable=int(used),
                             **describe(held, ref if used else None, center)))
        if used:
            for mag, tally in hits.items():
                amp = ref.flux * (10**(0.4 * mag) - 1)
                scores = [ref.score(v, amp * exp(-0.5 * ((v.mjd - center) / width)**2))
                          for v in held]
                n = sum(s >= 5 for s in scores)
                tally[0] += n >= 1
                tally[1] += n >= 2
        end = start
    n_all = sum(c["usable"] for c in controls)
    n_seen = sum(c["usable"] and c["n_visits"] > 0 for c in controls)
    simulations = [dict(target_id=tid, grid_shift_d=phase, sigma_d=width,
                        brightening_mag=mag, n_windows=n_all, n_sampled=n_seen,
                        n_one=one, n_two=two,
                        rate_one=one/n_all if n_all else None,
                        rate_two=two/n_all if n_all else None,
                        rate_one_sampled=one/n_seen if n_seen else None,
                        rate_two_sampled=two/n_seen if n_seen else None)
                   for mag, (one, two) in hits.items()]
    return controls, simulations


def grb_change(tid, visits, z):
    """Compare endpoints. Values describe total light at the matched position."""
    a, b = visits[0], visits[-1]
    dt = b.mjd - a.mjd
    if dt <= 0 or min(a.g.flux, b.g.flux) <= 0:
        return None
    dg = b.g.mag("g") - a.g.mag("g")
    err = hypot(a.g.mag_err, b.g.mag_err)
    ca, ea = a.color()
    cb, eb = b.color()
    has_color = None not in (ca, cb)
    return dict(target_id=tid, dt_obs_d=dt, dt_rest_d=dt / (1+z), delta_g=dg,
                delta_g_err=err, mag_per_rest_day=dg * (1+z) / dt,
                mag_per_rest_day_err=err * (1+z) / dt,
                delta_bp_rp=cb-ca if has_color else None,
                delta_bp_rp_err=hypot(ea, eb) if has_color else None)
