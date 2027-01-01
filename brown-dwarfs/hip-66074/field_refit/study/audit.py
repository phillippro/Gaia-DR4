"""Independent table checks requiring only the Python standard library."""
import csv, hashlib, itertools, math, statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
REF = ROOT / "reference"
LAWS = ("U", "S")
PHASES = ("training", "full")
MODELS = ("short", "long", "single")
CASES = ("base", "seasonal", "no_PS1", "no_late", "no_CFHT", "no_Euclid", "no_field")
NROWS = dict(
    isolation=32,
    original=47,
    fits=48,
    bridges=24,
    bridge_pairs=380,
    bridge_deletions=191,
    ratios=84,
    ratio_pairs=1316,
    ratio_deletions=665,
    scores=400,
    deletions=9008,
    methods=84,
    orbits=300,
    error_weights=16,
    scans=216,
    prediction=8,
    images=224,
)
if not __debug__:
    raise RuntimeError("Assertions must be active")


def read(path):
    with path.open(newline="") as f:
        data = list(csv.DictReader(f))
    assert data and all(None not in r and None not in r.values() for r in data)
    assert all(
        v.lower() not in ("nan", "+nan", "-nan", "inf", "+inf", "-inf")
        for r in data
        for v in r.values()
    )
    return data


def table(k):
    data = read(TABLES / (k + ".csv"))
    assert len(data) == NROWS[k], (k, len(data))
    return data


def by(data, *cols):
    d = defaultdict(list)
    for r in data:
        d[tuple(r[k] for k in cols)].append(r)
    return d


def index(data, *cols):
    g = by(data, *cols)
    assert len(data) == len(g)
    return {k: r[0] for k, r in g.items()}


def near(a, b, tol=1.0e-8):
    assert math.isfinite(float(a)) and abs(float(a) - float(b)) < tol, (a, b)


def values(row, *labels):
    return [float(row[k]) for k in labels]


def mean_log(data):
    nums = [float(r["logW"]) for r in data]
    t = min(nums)
    return t + math.log(statistics.mean(math.exp(v - t) for v in nums))


def jack(series):
    return math.sqrt(
        sum((len(x) - 1) / len(x) * sum((v - statistics.mean(x)) ** 2 for v in x) for x in series)
    )


def accept(r):
    size, peak, gap = values(r, "min_ess", "max_peak", "span")
    assert size > 0.0 and peak > 0.0 and gap >= -1.0e-9
    return int(size >= 100.0 and peak < 0.05 and max(gap, float(r.get("change_span", gap))) < 1.0)


def inputs():
    names = {p.stem for p in TABLES.glob("*.csv")}
    assert names == set(NROWS), names ^ set(NROWS)
    for k in ("inputs", "field_runs", "field_scores", "scores", "runs"):
        assert (REF / (k + ".csv")).is_file()
    assert (
        hashlib.sha256((REF / "inputs.csv").read_bytes()).hexdigest()
        == "bf5d26fa1422834431952a751e450ca50e808632daee9e6201ebd0a9e3ce3e51"
    )
    for v in read(REF / "inputs.csv"):
        assert hashlib.sha256((ROOT / v["path"]).read_bytes()).hexdigest() == v["sha256"]
    for v in table("isolation"):
        assert v["field"] == "0" and v["gaia_A"] == "86" and v["rv_A"] == "136"
        assert int(v["gaia_B"]) == (52 if v["phase"] == "training" else 79)
        assert max(values(v, "map_abs", "factor_abs", "logabs", "white_abs")) < 2.0e-8
    orig = index(read(REF / "runs.csv"), "name", "seed")
    for v in table("original"):
        r = orig[v["name"], v["seed"]]
        near(v["logW"], r["logW"])
        assert v["count"] == r["n"]
        assert (
            float(v["max_ln_error"]) <= float(v["max_ln_bound"]) and float(v["vs_previous"]) < 1.0e-8
        )
    assert sum(int(v["count"]) for v in table("original")) == 245122
    for v in table("fits"):
        i = list(itertools.product(LAWS, PHASES, MODELS)).index((v["law"], v["phase"], v["model"]))
        assert int(v["seed"]) - 26101 - 10 * i in range(4)
        single = v["model"] == "single"
        assert int(v["n"]) == (1536 if single else 2048) and int(v["sweeps"]) == (26 if single else 32)
        assert int(v["reps"]) == 2 and float(v["eff"]) == 0.74 and int(v["n_used"]) <= 2 * int(v["n"])
        assert max(values(v, "removed_ln", "tight_ln", "native_ln")) < 0.01
        assert (
            max(values(v, "removed_gaia_mas", "tight_gaia_mas", "tight_field_mas", "tight_late_mas"))
            < 0.001
        )
        assert (
            max(
                values(
                    v,
                    "density_ln",
                    "max_ratio_error",
                    "max_stat_error",
                    "block_err",
                    "native_grid_err",
                )
            )
            < 1.0e-6
        )
        assert 1.0 <= float(v["parent_ess"]) <= float(v["draw_ess"]) + 1.0e-6
        assert 1.0 - 1.0e-6 <= float(v["root_ess"]) <= float(v["parent_ess"]) + 1.0e-6
        assert float(v["peak"]) <= float(v["peak_root"]) + 1.0e-8
        assert int(v["n_checked"]) >= 3
    print("Input identities, sky maps, interacting replay and conditional likelihood checks passed")


class Ledger:
    def __init__(self):
        self.new = by(table("fits"), "law", "phase", "model")
        self.old = by(table("original"), "law", "phase", "model")
        assert len(self.new) == len(self.old) == 12
        self.names = {r["seed"]: r["name"] for r in table("fits") + table("original")}
        assert len(self.names) == 95 and len(set(self.names.values())) == 24
        keys = ("edge", "law", "phase", "model")
        self.e = index(table("bridges"), *keys)
        self.t = index(table("ratios"), "law", "phase", "model", "case")
        self.rem = index(table("bridge_deletions"), *keys, "seed")
        self.rt = index(table("ratio_deletions"), "law", "phase", "model", "case", "seed")
        self.ep = by(table("bridge_pairs"), *keys)
        self.tp = by(table("ratio_pairs"), "law", "phase", "model", "case")

    def endpoints(self, k):
        edge, l, t, m = k
        if edge == "field":
            return self.new[l, t, m], self.old[l, t, m]
        if edge == "late":
            return self.new[l, "training", m], self.new[l, "full", m]
        assert edge == "error"
        return self.new["U", t, m], self.new["S", t, m]

    def check(self):
        for k, r in self.e.items():
            A, B = self.endpoints(k)
            x, y = [{a["seed"]: a for a in group} for group in (A, B)]
            assert len(x) == int(r["na"]) and len(y) == int(r["nb"]) and not x.keys() & y.keys()
            const = {"field": 28.0, "late": 13.5, "error": 0.0}[k[0]] * math.log(2 * math.pi)
            near(const, r["constant"])
            near(r["direct"], mean_log(B) - mean_log(A) - const)
            near(r["difference"], float(r["bridge"]) - float(r["direct"]))
            assert (
                float(r["lo"]) <= float(r["bridge"]) <= float(r["hi"]) and float(r["overlap"]) >= 0.0
            )
            assert accept(r) == int(r["support"])
            for label in ("forward", "backward"):
                diag = {
                    a: r[label + "_" + b]
                    for a, b in zip(("min_ess", "max_peak", "span"), ("ess", "peak", "span"))
                }
                assert accept(diag) == int(r[label + "_support"])
            p = self.ep[k]
            assert set(index(p, "seed_a", "seed_b")) == set(itertools.product(x, y))
            for v in p:
                near(
                    v["direct"], float(y[v["seed_b"]]["logW"]) - float(x[v["seed_a"]]["logW"]) - const
                )
            near(r["span"], max(float(a["hi"]) for a in p) - min(float(a["lo"]) for a in p))
            assert float(r["min_ess"]) <= min(float(a["min_ess"]) for a in p) + 1.0e-8
            assert float(r["max_peak"]) >= max(float(a["max_peak"]) for a in p) - 1.0e-8
            for s in x.keys() | y.keys():
                row = self.rem[k + (s,)]
                near(
                    row["direct"],
                    mean_log([v for v in B if v["seed"] != s])
                    - mean_log([v for v in A if v["seed"] != s])
                    - const,
                )
                near(row["difference"], float(row["bridge"]) - float(row["direct"]))
            for c in ("bridge", "direct", "difference", "forward", "backward"):
                near(
                    r[c + "_scale"],
                    jack([[float(self.rem[k + (s,)][c]) for s in side] for side in (x, y)]),
                )
            if k[0] != "field":
                continue
            for c in CASES:
                q = k[1:] + (c,)
                t = self.t[q]
                pp = self.tp[q]
                assert set(index(pp, "seed_a", "seed_b")) == set(itertools.product(x, y))
                assert accept(t) == int(t["mix_support"])
                assert t["bridge_support"] == r["support"] and int(t["support"]) == accept(r) * accept(
                    t
                )
                near(t["min_ess"], min(float(a["min_ess"]) for a in pp))
                near(t["max_peak"], max(float(a["max_peak"]) for a in pp))
                near(
                    t["span"], max(float(a["upper"]) for a in pp) - min(float(a["lower"]) for a in pp)
                )
                near(
                    t["change_span"],
                    max(float(a["change_hi"]) for a in pp) - min(float(a["change_lo"]) for a in pp),
                )
                near(float(t["ratio"]) - float(t["change"]), r["bridge"])
                if c == "base":
                    near(t["change"], 0.0)
                if c == "no_field":
                    near(t["ratio"], 0.0)
                for attr in ("ratio", "change"):
                    near(
                        t[attr + "_scale"],
                        jack([[float(self.rt[q + (s,)][attr]) for s in side] for side in (x, y)]),
                    )
                for s in x.keys() | y.keys():
                    u = self.rt[q + (s,)]
                    near(float(u["ratio"]) - float(u["change"]), self.rem[k + (s,)]["bridge"])
        print("Verified 24 edges, 380 endpoint pairs, 84 mixture targets and 1,316 mixture pairs")

    def one(self, route, case, l, t, m, omit):
        def logz(dataset, key):
            return mean_log([r for r in dataset[key] if r["seed"] != omit])

        k = (l, t, m)
        if (
            route == "direct"
            or (route == "from_all" and case == "base")
            or (route == "from_omitted" and case == "no_field")
        ):
            x = logz(self.old if case == "base" else self.new, k)
            return x, x, x, 1
        if route in ("from_all", "from_omitted"):
            a = route == "from_all"
            v = self.t[k + (case,)]
            x = self.rt.get(k + (case, omit), v)
            q, low, high = ("change", "change_lo", "change_hi") if a else ("ratio", "lower", "upper")
            d = logz(self.old if a else self.new, k)
            ok = int(v["support"] if case not in ("base", "no_field") else v["bridge_support"])
            return d + float(x[q]), d + float(v[low]), d + float(v[high]), ok
        complete = route in ("from_full", "from_training")
        anchor = (l, route[5:], m) if complete else (route[5:], t, m)
        x = logz(self.new, anchor)
        ok = 1
        if anchor != k:
            edge = ("late", l, "both", m) if complete else ("error", "both", t, m)
            info = self.e[edge]
            d = float(info["constant"]) + float(self.rem.get(edge + (omit,), info)["bridge"])
            x += -d if route in ("from_full", "from_S") else d
            ok = int(info["support"])
        return x, x, x, ok

    def grid(self, route, l, case, omit=None):
        return [self.one(route, case, l, t, m, omit) for t in PHASES for m in MODELS]

    def quantities(self, points):
        # Short and long integrals relative to single B in ordinary linear units.
        st, lt, at, sf, lf, af = points
        ls = math.log(4.0)
        ll = math.log(3.5)
        a, b, c, d = math.exp(st - at), math.exp(lt - at), math.exp(sf - af), math.exp(lf - af)
        train = (ls * a + ll * b) / (ls + ll)
        full = (ls * c + ll * d) / (ls + ll)
        return dict(
            short_full=ls * c / (ls * c + ll * d),
            short_training=ls * a / (ls * a + ll * b),
            full_binary=math.log(full),
            training_binary=math.log(train),
            later_Gaia=math.log(full / train),
            short_long=math.log(c / d),
            short_long_training=math.log(a / b),
            short_later=math.log(c / a),
            long_later=math.log(d / b),
            odds_update=math.log(a * d / (b * c)),
        )

    def score_check(self):
        cols = ("route", "law", "case", "metric")
        result = index(table("scores"), *cols)
        deltas = index(table("deletions"), *cols, "seed")
        group = by(table("deletions"), *cols)
        assert set(result) == set(group)
        layouts = sorted(set(k[:3] for k in result))
        assert len(layouts) == 40
        needed = dict(
            short_full=(3, 4),
            short_training=(0, 1),
            full_binary=(3, 4, 5),
            training_binary=(0, 1, 2),
            later_Gaia=tuple(range(6)),
            short_long=(3, 4),
            short_long_training=(0, 1),
            short_later=(0, 2, 3, 5),
            long_later=(1, 2, 4, 5),
            odds_update=(0, 1, 3, 4),
        )

        def compare(route, l, case):
            return (
                (route, l, "base")
                if route in ("from_all", "from_omitted", "direct")
                else ("direct", l, "no_field")
            )

        for z in layouts:
            mat = self.grid(*z)
            actual = self.quantities([x[0] for x in mat])
            corners = [self.quantities(a) for a in itertools.product(*(x[1:3] for x in mat))]
            for k, v in actual.items():
                r = result[z + (k,)]
                near(v, r["value"])
                near(min(x[k] for x in corners), r["lo"])
                near(max(x[k] for x in corners), r["hi"])
                valid = math.prod(mat[i][3] for i in needed[k])
                assert int(r["support"]) == valid
                ref = result[compare(*z) + (k,)]
                near(r["change"], v - float(ref["value"]))
                assert int(r["change_support"]) == valid * int(ref["support"])
                near(r["change_lo"], float(r["lo"]) - float(ref["hi"]) if z[2] != "base" else 0.0)
                near(r["change_hi"], float(r["hi"]) - float(ref["lo"]) if z[2] != "base" else 0.0)
                samples = group[z + (k,)]
                vals = [float(p["value"]) for p in samples]
                near(r["delete_min"], min(vals))
                near(r["delete_max"], max(vals))
                groups = by(samples, "name")
                assert all(len(g) in (3, 4) for g in groups.values())
                for scale, attr in (("run_scale", "value"), ("change_scale", "change")):
                    near(r[scale], jack([[float(x[attr]) for x in v] for v in groups.values()]))
        for s, name in self.names.items():
            vals = {z: self.quantities([row[0] for row in self.grid(*z, omit=s)]) for z in layouts}
            for z, items in vals.items():
                for k, v in items.items():
                    r = deltas.get(z + (k, s))
                    if r is None:
                        r = result[z + (k,)]
                    else:
                        assert r["name"] == name
                    near(r["value"], v)
                    near(r["change"], v - vals[compare(*z)][k])
        print(
            "Checked 400 comparisons with all 64 corners of each integral box and 9,008 joint deletions"
        )
        return result


def science(scores):
    earlier = index(read(REF / "field_scores.csv"), "law", "case", "metric")
    for v in table("methods"):
        k = v["law"], v["case"], v["metric"]
        for name, route in (
            ("earlier", ""),
            ("direct", "direct"),
            ("omit_anchor", "from_omitted"),
            ("all_anchor", "from_all"),
        ):
            ref = earlier[k] if route == "" else scores.get((route,) + k)
            for suffix in (
                "value",
                "run_scale",
                "support",
                "change",
                "change_scale",
                "change_support",
            ):
                assert v[name + "_" + suffix] == (
                    ref.get(suffix, ref["support"]) if ref is not None else ""
                )
    for r in table("orbits"):
        q = values(r, "q05", "q16", "q50", "q84", "q95")
        assert q == sorted(q)
        k = r["parameter"]
        if k == "PB":
            lo, hi = {"short": (500, 2000), "long": (2000, 7000), "combined": (500, 7000)}[r["model"]]
            assert lo <= min(q) <= max(q) <= hi
        if k == "m2B":
            assert min(q) > 0.89 and max(q) <= 90.0
        if k == "mb":
            assert 45.0 <= min(q) <= max(q) <= 90.0
        if k in ("ew", "eB", "vratio", "qB", "beta"):
            assert min(q) >= 0 and max(q) < 1.0
    for r in table("error_weights"):
        p = [float(r["p" + str(j)]) for j in range(16)]
        assert min(p) >= 0.0
        near(sum(p), 1.0)
        near(sum(p[9::3]), r["p_slow"])
        if r["law"] == "S":
            near(r["p_slow"], 1.0)
    for name, pk, phase in (("scans", "scan", "training"), ("images", "image", "full")):
        a = index(table(name), "law", "model", pk)
        for (l, m, j), r in a.items():
            if name == "images":
                x, y, c = values(r, "sd_e", "sd_n", "corr")
                e, n = values(r, "residual_e", "residual_n")
                assert x > 0.0 and y > 0.0 and abs(c) < 1.0
                length = math.sqrt(((e / x) ** 2 + (n / y) ** 2 - 2 * c * e * n / x / y) / (1 - c * c))
                near(r["scaled_length"], length)
                for axis in ("e", "n"):
                    near(
                        float(r["measured_" + axis]) - float(r["predicted_" + axis]),
                        r["residual_" + axis],
                    )
            else:
                near(float(r["y"]) - float(r["predicted"]), r["residual"])
                assert float(r["sd"]) > 0.0
            if m != "combined":
                continue
            pr = float(scores["direct", l, "no_field", "short_" + phase]["value"])
            u = a[l, "short", j]
            v = a[l, "long", j]
            for axis in ("_e", "_n") if name == "images" else ("",):

                def moment(x):
                    r, s = values(x, "residual" + axis, "sd" + axis)
                    return r, r * r + s * s

                for i, (x, y, z) in enumerate(zip(moment(u), moment(v), moment(r))):
                    near(z, pr * x + (1.0 - pr) * y, 1.0e-6 if i else 1.0e-8)
    blocks = by(table("scans"), "law", "model")
    for r in table("prediction"):
        x = [abs(float(v["residual"])) for v in blocks[r["law"], r["model"]]]
        assert len(x) == 27
        near(math.sqrt(statistics.mean(v * v for v in x)), r["rms"])
        near(statistics.median(x), r["median_abs"])
        near(max(x), r["max_abs"])
    print(
        "Verified previous comparisons, orbit ranges, scan residuals and predictive moments for the 28 images"
    )


def main():
    inputs()
    ctx = Ledger()
    ctx.check()
    scores = ctx.score_check()
    science(scores)
    print("Audit passed", len(NROWS), "tables", sum(NROWS.values()), "rows")


if __name__ == "__main__":
    main()
