"""Joint run deletions for direct integrals and alternative normalizations."""
from collections import defaultdict
from dataclasses import dataclass
import math, itertools
from scipy.special import expit
from bridge import jackknife
from core import CASES, WEIGHTS, KEYS, PHASES, MODELS, LAWS, rows, save, key, REFERENCE, read

LOGS, LOGL = map(math.log, WEIGHTS)
ROUTES = ("direct", "from_omitted", "from_all", "from_training", "from_full", "from_U", "from_S")
METRICS = (
    "short_full",
    "short_training",
    "full_binary",
    "training_binary",
    "later_Gaia",
    "short_long",
    "short_long_training",
    "short_later",
    "long_later",
    "odds_update",
)
CASETABLE = {
    k: (
        ("base", "no_field")
        if k == "direct"
        else CASES
        if k in ("from_omitted", "from_all")
        else ("no_field",)
    )
    for k in ROUTES
}


def meanlog(x):
    a = max(x)
    return a + math.log(math.fsum(math.exp(v - a) for v in x) / len(x))


def mixed(a, b):
    x = a + LOGS
    y = b + LOGL
    return max(x, y) + math.log1p(math.exp(-abs(y - x)))


@dataclass(frozen=True)
class Value:
    v: float
    lo: float
    hi: float
    ok: int
    seeds: frozenset

    def minus(self, q):
        return Value(
            self.v - q.v, self.lo - q.hi, self.hi - q.lo, self.ok * q.ok, self.seeds | q.seeds
        )

    def binary(self, q):
        return Value(
            mixed(self.v, q.v),
            mixed(self.lo, q.lo),
            mixed(self.hi, q.hi),
            self.ok * q.ok,
            self.seeds | q.seeds,
        )

    def prob(self):
        def tr(a):
            return float(expit(a + LOGS - LOGL))

        return Value(tr(self.v), tr(self.lo), tr(self.hi), self.ok, self.seeds)


class Inputs:
    def __init__(self):
        self.seed_name = {}
        self.groups = defaultdict(list)
        for source, label in (("fits", "no_field"), ("original", "base")):
            for v in rows(source):
                s = int(v["seed"])
                assert s not in self.seed_name
                self.seed_name[s] = v["name"]
                self.groups[label, key(v)].append((s, float(v["logW"])))
        assert len(self.seed_name) == 95

        def ident(r):
            return (r["edge"],) + key(r)

        self.e = {ident(r): r for r in rows("bridges")}
        self.drop = {(ident(r), int(r["seed"])): r for r in rows("bridge_deletions")}
        self.rat = {(key(r), r["case"]): r for r in rows("ratios")}
        self.change = {(key(r), r["case"], int(r["seed"])): r for r in rows("ratio_deletions")}
        assert (len(self.e), len(self.rat), len(self.drop), len(self.change)) == (24, 84, 191, 665)

    def direct(self, label, k, omit):
        t = self.groups[label, k]
        z = meanlog([val for s, val in t if s != omit])
        return Value(z, z, z, 1, frozenset(s for s, val in t))

    def value(self, k, route, case, omit=None):
        law, phase, m = k
        if route == "direct":
            return self.direct(case, k, omit)
        if route in ("from_omitted", "from_all"):
            forward = route == "from_omitted"
            base = "no_field" if forward else "base"
            if case == base:
                return self.direct(base, k, omit)
            a = self.direct("no_field", k, omit)
            b = self.direct("base", k, omit)
            u = self.rat[k, case]
            v = self.change.get((k, case, omit), u)
            col, lo, hi = (
                ("ratio", "lower", "upper") if forward else ("change", "change_lo", "change_hi")
            )
            anchor = a if forward else b
            center = anchor.v + float(v[col])
            l, h = (
                (anchor.v + float(u[lo]), anchor.v + float(u[hi]))
                if omit is None
                else (center, center)
            )
            # Integrals for any case here are referenced to either the omitted
            # or complete likelihood convention. The field constant cancels in all contrasts.
            bridge_only = case in ("base", "no_field")
            ok = int(u["bridge_support" if bridge_only else "support"])
            return Value(center, l, h, ok, a.seeds | b.seeds)
        assert case == "no_field"
        if route in ("from_training", "from_full"):
            forward = route == "from_training"
            fkey = ("late", law, "both", m)
            anchor = (law, "training" if forward else "full", m)
        else:
            assert route in ("from_U", "from_S")
            forward = route == "from_U"
            fkey = ("error", "both", phase, m)
            anchor = ("U" if forward else "S", phase, m)
        a = self.direct("no_field", anchor, omit)
        if anchor == k:
            return a
        b = self.direct("no_field", k, omit)
        e = self.e[fkey]
        q = self.drop.get((fkey, omit), e)
        delta = (1.0 if forward else -1.0) * (float(q["bridge"]) + float(e["constant"]))
        return Value(a.v + delta, a.v + delta, a.v + delta, int(e["support"]), a.seeds | b.seeds)


def metrics(grid):
    def read_phase(t):
        s, l, z = (grid[t, k] for k in MODELS)
        return s.minus(l), s.binary(l).minus(z), s.minus(z), l.minus(z)

    a, b, c, d = read_phase("full")
    e, f, g, h = read_phase("training")
    return dict(
        zip(METRICS, (a.prob(), e.prob(), b, f, b.minus(f), a, e, c.minus(g), d.minus(h), e.minus(a)))
    )


def collect(ctx, omit=None):
    result = {}
    for route in ROUTES:
        for law in LAWS:
            for case in CASETABLE[route]:
                grid = {
                    (t, m): ctx.value((law, t, m), route, case, omit)
                    for t, m in itertools.product(PHASES, MODELS)
                }
                vals = metrics(grid)
                for metric, q in vals.items():
                    if route in ROUTES[:3]:
                        if case == "base":
                            delta = Value(0.0, 0.0, 0.0, q.ok, q.seeds)
                        else:
                            delta = q.minus(result[route, law, "base", metric][0])
                    else:
                        delta = q.minus(result["direct", law, "no_field", metric][0])
                    result[route, law, case, metric] = (q, delta)
    return result


def check_previous(out):
    old = [
        r
        for r in read(REFERENCE / "scores.csv")
        if r["route"] == "direct" and float(r["fraction"]) in (0.0, 1.0)
    ]
    assert len(old) == 16
    right = {
        "short": "short_later",
        "long": "long_later",
        "combined": "later_Gaia",
        "log_odds_update": "odds_update",
        "long_full": "short_full",
        "long_training": "short_training",
        "binary_full": "full_binary",
        "binary_training": "training_binary",
    }
    for r in old:
        law = "U" if float(r["fraction"]) == 0.0 else "S"
        attr = right[r["metric"]]
        (actual,) = [
            v
            for v in out
            if v["law"] == law
            and v["route"] == "direct"
            and v["case"] == "base"
            and v["metric"] == attr
        ]
        center = 1.0 - actual["value"] if r["metric"].startswith("long_") else actual["value"]
        assert abs(center - float(r["estimate"])) < 1.0e-8, (r["metric"], center, r["estimate"])
        assert abs(actual["run_scale"] - float(r["run_scale"])) < 1.0e-8


def run():
    ctx = Inputs()
    truth = collect(ctx)
    all_d = {s: collect(ctx, s) for s in sorted(ctx.seed_name)}
    result = []
    deletions = []
    for ky, (v, d) in truth.items():
        route, law, case, metric = ky
        base = dict(route=route, law=law, case=case, metric=metric)
        x = defaultdict(list)
        y = defaultdict(list)
        for s in sorted(v.seeds | d.seeds):
            a, b = all_d[s][ky]
            name = ctx.seed_name[s]
            x[name].append(a.v)
            y[name].append(b.v)
            deletions.append(dict(**base, seed=s, name=name, value=a.v, change=b.v))
        assert all(len(a) in (3, 4) for a in x.values())
        values = [q for a in x.values() for q in a]
        result.append(
            dict(
                **base,
                value=v.v,
                lo=v.lo,
                hi=v.hi,
                run_scale=jackknife(list(x.values())),
                delete_min=min(values),
                delete_max=max(values),
                support=v.ok,
                change=d.v,
                change_lo=d.lo,
                change_hi=d.hi,
                change_scale=jackknife(list(y.values())),
                change_support=d.ok,
            )
        )
    assert len(result) == 400
    check_previous(result)
    save("scores", result)
    save("deletions", deletions)
    print("Checked earlier endpoints and joint deletions", len(result), len(deletions))


if __name__ == "__main__":
    run()
