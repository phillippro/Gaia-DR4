"""Independent reduction of archived pairs for the HAT-P-7 manuscript.

Only Python's standard library is needed. The simulation code is never imported.
All resampling units are orbital draws. A pair contains both values of B.
"""
import csv
import hashlib
import math
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1]
SYSTEM = PAPER.parent
DIRECT = SYSTEM / "direct"
DATA = DIRECT / "results"
OUT = PAPER / "generated"
AGE = "2000000"
GROUPS = {"main": "Baseline", "tight": "Tighter tolerance", "weak": "Weaker planetary tide",
          "full": "All-mass 1PN", "rep": "New draws"}
LOSS = {"escape", "disruption_A", "disruption_c", "disruption_B", "impact_A"}
HOT = {"hot_prograde", "hot_retrograde"}
EVIDENCE = {}


def source(path):
    EVIDENCE[str(path.relative_to(SYSTEM))] = hashlib.sha256(path.read_bytes()).hexdigest()
    return path


def read(name, directory=DATA):
    with source(directory / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def keyed(rows, *keys):
    out = {tuple(r[k] for k in keys): r for r in rows}
    assert len(out) == len(rows), keys
    return out


def at(rows, **fields):
    return [r for r in rows if all(str(r[k]) == str(v) for k, v in fields.items())]


def select(rows, **fields):
    match = at(rows, **fields)
    assert len(match) == 1, (fields, len(match))
    return match[0]


def quantile(values, p):
    """Linear interpolation on sorted sample values for descriptive summaries."""
    v = sorted(map(float, values))
    x = p * (len(v) - 1)
    i = int(x)
    return v[i] + (x - i) * (v[math.ceil(x)] - v[i])


def add_sums(first, second):
    result = Counter()
    for x, n in first.items():
        for y, m in second.items():
            result[x + y] += n * m
    return result


def flip(differences):
    """Two-sided exact test under exchangeability of the signs of draw effects."""
    total = abs(sum(differences))
    sums = Counter({0: 1})
    for d in differences:
        if d:
            sums = add_sums(sums, Counter([d, -d]))
    return sum(c for k, c in sums.items() if abs(k) >= total) / sum(sums.values())


@lru_cache(maxsize=None)
def bootstrap(differences):
    """Integer counts of all ordered draws with replacement from the empirical sample."""
    weights = Counter(differences)
    hist = Counter({0: 1})
    n = len(differences)
    for _ in range(n):
        hist = add_sums(hist, weights)
    assert n and sum(hist.values()) == n**n
    return hist


def tails(hist, denominator):
    """Inverse-CDF percentile endpoints, in percentage points."""
    n = sum(hist.values())
    def q(k):
        cumul = 0
        for x, count in sorted(hist.items()):
            cumul += count
            if 40 * cumul >= k * n:
                return float(Fraction(100*x, denominator))
    return q(1), q(39)


def effect(rows, field):
    """Average paired effect when every draw has equal phase multiplicity."""
    sizes = Counter(r["id"] for r in rows)
    assert len(set(sizes.values())) == 1
    by_draw = defaultdict(int)
    table = Counter()
    for r in rows:
        x, y = r[field + "_0"], r[field + "_1"]
        assert x in (0, 1) and y in (0, 1)
        table[x, y] += 1
        by_draw[r["id"]] += y - x
    ds = tuple(sorted(by_draw.values()))
    lo, hi = tails(bootstrap(ds), len(rows)) if len(set(ds)) > 1 else ("", "")
    result = dict(pairs=len(rows), draws=len(ds), without=table[1, 0] + table[1, 1],
                  with_B=table[0, 1] + table[1, 1], only0=table[1, 0], only1=table[0, 1],
                  both=table[1, 1], neither=table[0, 0], delta_pp=100*sum(ds)/len(rows),
                  lo95_pp=lo, hi95_pp=hi, p_flip=flip(ds), positive_draws=sum(d > 0 for d in ds),
                  negative_draws=sum(d < 0 for d in ds))
    return result, ds


def binomial_bounds(k, n, tail=.0125):
    """Clopper-Pearson with a specified probability in each tail for n <= 96."""
    assert 0 <= k <= n <= 96 and n and 0 < tail < .5
    def invert(last, prob):
        lo, hi = 0., 1.
        for _ in range(60):
            x = (lo+hi)/2
            p = math.fsum(math.comb(n, j)*x**j*(1-x)**(n-j) for j in range(last+1))
            if p > prob:
                lo = x
            else:
                hi = x
        return (lo+hi)/2
    return (invert(k-1, 1-tail) if k else 0., invert(k, tail) if k < n else 1.)


def rare_bounds(estimate):
    """Conservative 95% interval per endpoint for independent pairs only.

    P(only with B) and P(only without B) are marginal binomial proportions.
    Bound both at 97.5% coverage, then subtract their extreme points. Bonferroni
    does not assume independence of the two directions of discordance.
    """
    n = estimate["pairs"]
    assert n == estimate["draws"] and estimate["group"] == "rep"
    p, m = (binomial_bounds(estimate[key], n) for key in ("only1", "only0"))
    return dict(endpoint=estimate["endpoint"], n=n, only_with=estimate["only1"],
                only_without=estimate["only0"], plus_lo=p[0], plus_hi=p[1],
                minus_lo=m[0], minus_hi=m[1], lo95_pp=100*(p[0]-m[1]),
                hi95_pp=100*(p[1]-m[0]))


def interaction(rows, subset="passes"):
    """Loss difference among passing draws minus the difference among failing draws.

    Resample within the two strata. One integer denominator avoids floating-point
    ties in the distribution of the difference between independent draw averages.
    """
    split = [[r for r in rows if r[subset] == v] for v in (True, False)]
    assert not ({r["id"] for r in split[0]} & {r["id"] for r in split[1]})
    (left, a), (right, b) = [effect(z, "loss") for z in split]
    n, m = [len(z) for z in split]
    dist = add_sums({d*m: c for d, c in bootstrap(a).items()},
                    {-d*n: c for d, c in bootstrap(b).items()})
    lo, hi = tails(dist, n*m)
    return dict(pass_pairs=n, fail_pairs=m, pass_draws=len(a), fail_draws=len(b),
                pass_pp=left["delta_pp"], fail_pp=right["delta_pp"],
                difference_pp=left["delta_pp"] - right["delta_pp"], lo95_pp=lo, hi95_pp=hi)


def check_stability(r):
    """Holman & Wiegert (1999), Eq. 1. This is only a diagnostic for A and c."""
    u, a, e = float(r["mu"]), float(r["ac"]), float(r["ec"])
    assert abs(u - float(r["mc"])/(float(r["mc"]) + float(r["ma"]))) < 1e-10
    crit = a * (.464 - .380*u - .631*e + .586*u*e + (.150 - .198*u)*e*e)
    assert abs(crit - float(r["a_crit"])) < 1e-9
    passes, grid = crit >= 3., .1 <= u <= .9 and 0 <= e <= .8
    assert (str(passes), str(grid)) == (r["passes"], r["on_grid"])
    return passes, grid


def escape_clearance(ic, state, end):
    """Use actual sampled separations to each star, in units of its tidal radius."""
    assert state["state"] == end["state"] == end["derived"] == "escape"
    assert float(end["yr"]) <= int(AGE) and abs(float(end["yr"]) - float(state["yr"])) < 1e-4
    assert float(end["d_bary"]) > float(end["escape_limit"]) >= 10000
    assert float(end["radial_speed"]) > 0 and float(end["specific_energy"]) > 0
    m, radius = 1.84/1047.35, 16.9*4.26352e-5
    masses = [float(ic["ma"]), float(ic["mc"])] + ([.15] if ic["B"] == "1" else [])
    scaled = [float(state[key]) / (radius*(star/m)**(1/3))
              for star, key in zip(masses, ("dmin", "dmin_c", "dmin_B"))]
    assert math.isclose(scaled[0], 2*float(state["min_d_over_dis"]), rel_tol=1e-9)
    return min(scaled)


def pairs():
    """Join each branch back to its source orbit, independent endpoint and age record."""
    ic = keyed(read("stability_inputs"), "population", "j")
    ends = keyed(read("endpoint_checks"), "group", "j")
    raw = keyed(read("latest"), "group", "j")
    agreed = keyed(at(read("agreement_outcomes"), age=AGE), "group", "j")
    data = read("pairs_2myr")
    assert len(data) == 480 and {r["age"] for r in data} == {AGE}
    assert Counter(r["group"] for r in data) == {g: 96 for g in GROUPS}
    keyed(data, "group", "id", "phase")
    for r in data:
        group = r["group"]
        pop = "replication" if group == "rep" else "original"
        assert int(r["j_1"]) == int(r["j_0"]) + 1
        for b in ("0", "1"):
            j = r["j_" + b]
            orbit = ic[pop, j]
            assert (orbit["id"], orbit["phase"], orbit["B"], orbit["source"]) == (
                r["id"], r["phase"], b, r["source"])
            assert abs(float(r["qc0"]) - float(orbit["qc0"])) < 1e-8
            passes, grid = check_stability(orbit)
            if b == "1":
                assert (r["passes"], r["grid"]) == (passes, grid)
            r.update(passes=passes, grid=grid, acrit=float(orbit["a_crit"]))
            label = r["outcome_" + b]
            assert label in LOSS | HOT | {"other_active"}
            ref = agreed[group, j]
            for endpoint, yes in [("loss", label in LOSS), ("hot", label in HOT),
                                  ("escape", label == "escape"), ("entry", bool(r["t_HJ_" + b])),
                                  ("e90", bool(r["t_e90_" + b]))]:
                r[endpoint + "_" + b] = int(yes)
            assert int(ref["loss"]) == r["loss_" + b]
            assert int(ref["HJ_at"]) == r["hot_" + b] <= r["entry_" + b]
            r["clearance_" + b] = ""
            if label == "escape":
                assert r["direct_" + b] == "escape"
                r["clearance_" + b] = escape_clearance(orbit, raw[group, j], ends[group, j])
    return data


def compare(rows):
    combined = read("agreement_contrasts")
    initial = read("contrasts")
    screened = read("stability_agreement")
    estimates, differences = [], []
    for group in GROUPS:
        block = at(rows, group=group)
        assert len({r["id"] for r in block}) == (96 if group == "rep" else 24)
        for subset, sample in [
            ("all", block),
            ("passes", [r for r in block if r["passes"]]),
            ("fails", [r for r in block if not r["passes"]]),
            ("passes_on_grid", [r for r in block if r["passes"] and r["grid"]]),
            ("fails_on_grid", [r for r in block if not r["passes"] and r["grid"]]),
        ]:
            for endpoint in ("hot", "loss", "escape", "entry", "e90"):
                result, _ = effect(sample, endpoint)
                estimates.append(dict(group=group, subset=subset, endpoint=endpoint, **result))
                if endpoint in {"hot", "loss"} and subset != "fails_on_grid":
                    ref = combined if subset == "all" else screened
                    tag = "HJ_at" if endpoint == "hot" else "loss"
                elif endpoint in {"entry", "e90"} and subset == "all":
                    ref, tag = initial, ("HJ" if endpoint == "entry" else "e90")
                else:
                    continue
                saved = select(ref, group=group, age=AGE, subset=subset, endpoint=tag)
                for key in ("without", "with_B", "pairs", "draws", "both", "only0", "only1"):
                    assert int(saved[key]) == result[key], (group, subset, endpoint, key)
                for key in ("p_flip", "delta_pp"):
                    assert math.isclose(float(saved[key]), result[key], abs_tol=1e-10)
                if subset == "all" and endpoint in {"loss", "hot"}:
                    for key in ("lo95_pp", "hi95_pp"):
                        if result[key] == "":
                            assert not saved[key]
                        else:
                            assert abs(float(saved[key]) - result[key]) < 1e-8
        for name, sample in [("all", block), ("on_grid", [r for r in block if r["grid"]])]:
            differences.append(dict(group=group, subset=name, **interaction(sample)))
    return estimates, differences


def forecast(period_days=2.204735417):
    """A synthetic circular reference orbit. No fit to timing or velocity data."""
    G, M, m, R = 39.476926421373, 1.51, 1.84/1047.35, 1.99*.00465047
    year, k2, q0 = 365.25*86400, .03, 1e7
    period = period_days / 365.25
    n = math.tau / period
    a = (G*(M + m)/n**2)**(1/3)
    tau = .5 / q0 / math.sqrt(G*(M + m)/27)
    result = []
    for psi in (83, 90, 111):
        for factor in (1., .1):
            slow = 1 - period_days / 7*math.cos(math.radians(psi))
            frac = -18*k2*tau*factor*n*n*(m/M)*(R/a)**5*slow
            da8 = -96*k2*tau*factor*G*(M+m)*(m/M)*R**5*slow
            assert math.isclose(frac, (3/16)*da8/a**8, rel_tol=1e-12)
            # Freeze the spin-projection factor at unity only in the polar example.
            rdis = 2*16.9*4.26352e-5*(M/m)**(1/3)
            delay = (a**8-rdis**8)/(-da8) if psi == 90 else None
            if delay:
                assert math.isclose(delay, -3/(16*frac)*(1-(rdis/a)**8), rel_tol=1e-12)
            result.append(dict(psi_deg=psi, lag_fraction=factor, lag_s=tau*factor*year,
                               a_au=a, period_d=period_days, pdot_ms_yr=period*frac*year*1000,
                               equivalent_accel_mps_yr=299792458*frac,
                               fixed_polar_time_myr=delay/1e6 if delay else ""))
    return result
