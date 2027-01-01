"""Fixed design, input identities and common arithmetic for the omitted-field experiment."""
from pathlib import Path
import csv, hashlib, itertools, math, sys
import numpy as np
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
TABLES = ROOT / "tables"
REFERENCE = ROOT / "reference"
CASES = ("base", "seasonal", "no_PS1", "no_late", "no_CFHT", "no_Euclid", "no_field")
FILTERS = {
    "no_PS1": ("PS1",),
    "no_late": ("CFHT", "Euclid"),
    "no_CFHT": ("CFHT",),
    "no_Euclid": ("Euclid",),
    "no_field": ("PS1", "CFHT", "Euclid"),
}
LAWS = ("U", "S")
PHASES = ("training", "full")
MODELS = ("short", "long", "single")
BANDS = MODELS[:2]
KEYS = tuple(itertools.product(LAWS, PHASES, MODELS))
WEIGHTS = np.log([4.0, 3.5]) / math.log(14.0)
assert abs(WEIGHTS.sum() - 1.0) < 1.0e-15
CONSTANT = 28 * math.log(2 * math.pi)
ORIGINAL = (
    "g_testEarlyShort",
    "g_testEarlyLong",
    "g_earlyMixA",
    "g_testFullShort",
    "g_testFullLong",
    "g_gridA",
    "g_slowTS",
    "g_slowTL",
    "g_slowTA",
    "g_slowFS",
    "g_slowFL",
    "g_slowFA",
)
MAP = dict(zip(ORIGINAL, KEYS))


def read(f):
    with f.open(newline="") as s:
        return list(csv.DictReader(s))


def rows(k):
    return read(TABLES / (k + ".csv"))


def save(k, data):
    data = list(data)
    assert data and all(list(v) == list(data[0]) for v in data)
    TABLES.mkdir(exist_ok=True)
    f = TABLES / (k + ".csv")
    g = f.with_suffix(".part")
    with g.open("w", newline="") as s:
        w = csv.DictWriter(s, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    g.replace(f)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def check_inputs():
    t = REFERENCE / "inputs.csv"
    assert sha(t) == "bf5d26fa1422834431952a751e450ca50e808632daee9e6201ebd0a9e3ce3e51"
    inp = read(t)
    assert len(inp) == 27
    for r in inp:
        assert sha(ROOT / r["path"]) == r["sha256"], r["path"]
    assert {r["path"] for r in inp if r["sha256"] != r["original_sha256"]} == {
        "src/measurements.py",
        "src/priors.py",
    }


def setup(key):
    law, phase, model = key
    return dict(
        s="g",
        bridge="guide",
        sky="gpGrid",
        early_b=phase == "training",
        slow_only=law == "S",
        inner="A" if model == "single" else "AB",
        bsearch="wide" if model == "single" else "g" + model,
        omit_field=True,
    )


def key(r):
    return r["law"], r["phase"], r["model"]


def jobs():
    for rep in range(4):
        for i, (law, phase, model) in enumerate(KEYS):
            name = "g_omit" + law + phase[0].upper() + ("A" if model == "single" else model[0].upper())
            yield dict(
                law=law,
                phase=phase,
                model=model,
                name=name,
                seed=26101 + 10 * i + rep,
                n=1536 if model == "single" else 2048,
                sweeps=26 if model == "single" else 32,
                reps=2,
                eff=0.74,
            )


def previous():
    records = read(REFERENCE / "runs.csv")
    assert len(records) == 47 and set(v["name"] for v in records) == set(ORIGINAL)
    for r in records:
        law, phase, model = MAP[r["name"]]
        yield dict(
            law=law,
            phase=phase,
            model=model,
            name=r["name"],
            seed=int(r["seed"]),
            count=int(r["n"]),
            logW=float(r["logW"]),
        )


def frozen_path(r):
    return ROOT / "endpoints" / (r["name"] + "_" + str(r["seed"]) + ".npz")


def logmean(x):
    return float(logsumexp(x) - math.log(len(x)))


def ess(parent, w):
    v = np.bincount(parent, weights=w)
    assert abs(v.sum() - 1) < 2.0e-8 and min(v) >= 0
    return 1.0 / (v @ v), v.max()


def supported(n, peak, span):
    return int(n >= 100.0 and peak < 0.05 and span < 1.0)


def save_npz(path, **kw):
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix(".partial.npz")
    np.savez_compressed(tmp, **kw)
    tmp.replace(path)
