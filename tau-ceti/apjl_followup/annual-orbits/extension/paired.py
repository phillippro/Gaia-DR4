"""Cross-fitted period searches and paired orbit injections on the frozen field stars.

At every trial period the null and alternative share the nuisance model.
Only the alternative includes the four orbital coefficients. No network access.
All angular data are in microarcseconds. Run from the release root with
python3 -B extension/paired.py. See Protocol.md and README.md.
"""
import os

for v in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[v] = "1"
import argparse, math, sys, itertools
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = HERE / "results"
sys.path.insert(0, str(HERE.parent / "uniform"))
from select_stars import read, save, index, DATA, OUT, LABELS, digest
from projection import design, ellipse
from gradient import line

GRID = np.sort(np.r_[np.arange(210.0, 510.0), 365.25])
WINDOWS = ("short", "year", "long")
METHODS = ("sky", "free", "fixed", "calibrated", "zero", "wide", "trend")
TAIL = (0.05, 0.01, 0.1)
SEED = 20261230
NS = 512
AMPLITUDES = np.array([0.5, 1.0, 1.5, 2.0])
assert NS % len(AMPLITUDES) == 0


def read_fields():
    stars = index(OUT / "field.tsv")
    series = {}
    for sid, rows in itertools.groupby(read(DATA / "visits.tsv.gz"), lambda x: x["source_id"]):
        if sid in stars:
            assert sid not in series
            d = design(list(rows))
            assert len(d.t) == int(stars[sid]["visits"])
            series[sid] = SimpleNamespace(t=d.t, sigma=d.sigma, X=d.X, y=d.y)
    assert len(series) == 1592 and set(series) == set(stars)
    return stars, series


def fit_calibrations(stars):
    """Fit every single and double exclusion once. No held-out positions in training."""
    fits = {}
    for band in LABELS:
        sub = [r for r in stars.values() if r["band"] == band]
        reg = np.array([int(r["region"]) for r in sub])
        G, b = np.array([[float(r["G"]), float(r["offset"])] for r in sub]).T
        for a in range(12):
            for j in range(a, 12):
                mask = (reg != a) & (reg != j)
                x, y = G[mask], b[mask]
                m = np.median(y)
                s = 1.4826 * np.median(np.abs(y - m))
                c, t = line(x, y)
                st = 1.4826 * np.median(np.abs(y - c - t * x))
                assert s > 0 and st > 0 and len(y) > 30
                fits[band, a, j] = (m, s, c, t, st)
    return fits


def recipes(fit, g):
    m, s, c, t, st = fit
    return [(0.0, 0.0), (0.0, np.inf), (m, 0.0), (m, s), (0.0, s), (m, 2 * s), (c + t * g, st)]


def curves(t, X, P=GRID):
    a = 2 * np.pi / P[:, None] * (t[None, :] - t.mean())
    return np.concatenate(
        (np.cos(a)[:, :, None] * X[None, :, :2], np.sin(a)[:, :, None] * X[None, :, :2]),
        axis=-1,
    )


def basis(H):
    q, r = np.linalg.qr(H, mode="reduced")
    small = np.min(abs(np.diagonal(r, axis1=-2, axis2=-1)), axis=-1)
    large = np.linalg.norm(H, axis=(-2, -1))
    for j in np.flatnonzero(small < 1.0e-9 * large):
        u, s, v = np.linalg.svd(H[j], full_matrices=False)
        q[j] = u * (s > s[0] * 1.0e-10)
    return q


class Scan:
    """Factor the orbit search once per star.

    Residualize all whitened quantities against X. With e the unit
    residualized constant and B an orthonormal orbit basis, write
    h = B^T e. After marginalizing a scalar prior the residual metric is
    I - (1-k) e e^T. The orbital normal matrix is I - (1-k) h h^T.
    Only the direction parallel to h changes. The limit k=0 profiles out
    a constant. This form avoids both an inverse and repeated data fits.
    """

    def __init__(self, d, periods=GRID):
        self.data = d
        self.n = len(d.t)
        self.grid = np.asarray(periods)
        self.X = d.X / d.sigma[:, None]
        self.Q = np.linalg.qr(self.X, mode="reduced")[0]
        one = 1 / d.sigma
        z = one - self.Q @ (self.Q.T @ one)
        self.D = z @ z
        self.u = z / np.sqrt(self.D)
        H = curves(d.t, self.X, self.grid)
        H -= self.Q @ (self.Q.T @ H)
        B = basis(H).transpose(0, 2, 1)
        self.B = np.ascontiguousarray(B.reshape(-1, self.n))
        h = (self.B @ self.u).reshape(-1, 4)
        self.f = np.minimum(1.0, np.sum(h * h, axis=1))
        self.proj = np.sqrt(self.f)
        self.unit = h / np.maximum(self.proj[:, None], 1.0e-50)
        r = d.y / d.sigma
        a = self.u @ r
        self.offset = a / np.sqrt(self.D)
        r = r - self.Q @ (self.Q.T @ r) - self.u * a
        self.scale = np.sqrt((r @ r) * self.n / (self.n - 6) / np.sum(one ** 2))
        assert self.scale > 0 and self.D > 0

    def components(self, Y):
        A = np.asarray(Y).reshape(self.n, -1) / self.data.sigma[:, None]
        a = self.u @ A
        R = A - self.Q @ (self.Q.T @ A) - self.u[:, None] * a
        E = (R * R).sum(0)
        q = (self.B @ R).reshape(len(self.grid), 4, -1)
        l = np.einsum("ij,ijk->ik", self.unit, q)
        perp = np.einsum("ijk,ijk->ik", q, q) - l * l
        return a, E, l, perp

    def score(self, comp, m=0.0, width=0.0, raw=False):
        a, E, l, perp = comp
        t = a - float(m) * np.sqrt(self.D)
        k = 0.0 if np.isinf(width) else 1.0 / (1.0 + self.D * float(width) ** 2)
        den = (1 - self.f) + self.f * k
        nom = (l + self.proj[:, None] * (k * t)) ** 2
        reduced = (
            perp
            + np.divide(nom, den[:, None], out=np.zeros_like(nom), where=den[:, None] > 1.0e-12)
        ) / (E + k * t * t)
        if raw:
            return reduced
        i = np.argmax(reduced, axis=0)
        peak = reduced[i, np.arange(len(i))]
        if np.max(peak) > 1.00000001 or np.min(peak) < -1.0e-9:
            raise ArithmeticError("fractional RSS reduction outside [0,1]")
        val = -self.n * np.log1p(-np.clip(peak, 0.0, 1.0 - 1.0e-15))
        return val, self.grid[i]


def annual(p):
    return (p >= 310) & (p < 410)


def one_raw(task):
    sid, star, d, local = task
    a = Scan(d)
    k = int(star["region"])
    assert abs(a.offset - float(star["offset"])) < 1.0e-5
    comp = a.components(d.y)
    out = []
    for j, fit in enumerate(local):
        for tag, (m, sd) in zip(METHODS, recipes(fit, float(star["G"]))):
            score, p = a.score(comp, m, sd)
            out.append((j, tag, score.item(), p.item()))
    truth = np.array([(x[2], x[3]) for x in out if x[0] == k])
    arr = np.array([x[2] for x in out]).reshape(12, len(METHODS))
    return sid, truth, arr, a.scale, a.D


def cuts(a):
    n = len(a)
    return [np.sort(a, axis=0)[min(n, math.ceil((1 - p) * (n + 1))) - 1] for p in TAIL]


def raw(stars, series, cal, pool):
    def jobs():
        for sid, r in stars.items():
            k = int(r["region"])
            my = [cal[r["band"], min(k, j), max(k, j)] for j in range(12)]
            yield sid, r, series[sid], my

    samples = {}
    train = defaultdict(list)
    results = map(one_raw, jobs()) if pool is None else pool.map(one_raw, jobs(), chunksize=12)
    for sid, truth, arr, s, D in results:
        samples[sid] = truth, s, D
        r = stars[sid]
        for j in range(12):
            if int(r["region"]) != j:
                train[r["band"], j].append(arr[j])
    cutoffs = {k: cuts(np.array(scores)) for k, scores in train.items()}
    records = []
    for sid, r in stars.items():
        k = int(r["region"])
        lookup = r["band"], k
        truth, s, D = samples[sid]
        levels = np.asarray(cutoffs[lookup])
        mset = recipes(cal[r["band"], k, k], float(r["G"]))
        for j, (name, (m, width)) in enumerate(zip(METHODS, mset)):
            score, period = truth[j]
            flag = score > levels[0, j]
            records.append(
                dict(
                    source_id=sid,
                    band=r["band"],
                    G=r["G"],
                    region=k,
                    method=name,
                    m=m,
                    sd=width if np.isfinite(width) else "free",
                    D=D,
                    scale=s,
                    ntrain=len(train[lookup]),
                    score=score,
                    peak=period,
                    cut05=levels[0, j],
                    cut01=levels[1, j],
                    cut10=levels[2, j],
                    flag=int(flag),
                    ann=int(flag and annual(period)),
                )
            )
    assert len(records) == 1592 * len(METHODS)
    return records


def injections(sid, d, s):
    """Random Keplerians. Pair every inclination, phase and noise realization."""
    rng = np.random.default_rng([SEED, int(sid)])
    a = np.tile(np.repeat(AMPLITUDES, NS // 4), 3)
    periods = rng.uniform(0.0, 100.0, 3 * NS) + np.repeat([210.0, 310.0, 410.0], NS)
    ecc = rng.uniform(0.0, 0.6, len(a))
    ci = rng.uniform(-1.0, 1.0, len(a))
    node, omega, ph = rng.uniform(0.0, 2 * np.pi, (3, len(a)))
    u, v = ellipse(d.t[:, None] - np.mean(d.t), periods, ecc, -ph * periods / (2 * np.pi))
    x = u * np.cos(omega) - v * np.sin(omega)
    z = (u * np.sin(omega) + v * np.cos(omega)) * ci
    l = d.X[:, 0, None]
    h = d.X[:, 1, None]
    motion = (l * np.sin(node) + h * np.cos(node)) * x + (
        l * np.cos(node) - h * np.sin(node)
    ) * z
    return periods, a, d.y[:, None] + motion * (s * a)


def recover(task):
    sid, d, row = task
    assert [v["method"] for v in row] == list(METHODS)
    s = Scan(d)
    p, A, Z = injections(sid, d, s.scale)
    n = len(p)
    values = np.empty((len(METHODS), n))
    pmax = np.empty_like(values)
    for i in range(0, n, 256):
        sl = slice(i, i + 256)
        comp = s.components(Z[:, sl])
        for j, v in enumerate(row):
            width = np.inf if v["sd"] == "free" else float(v["sd"])
            values[j, sl], pmax[j, sl] = s.score(comp, v["m"], width)
    near = abs(pmax / p - 1) <= 0.05
    masks = {k: (p >= a) & (p < a + 100) for k, a in zip(WINDOWS, [210, 310, 410])}
    core = masks["year"]
    slices = {**masks, "inner": (p >= 345) & (p < 385)}
    for ix, a in enumerate(AMPLITUDES):
        slices["a" + str(ix)] = core & (A == a)
    winner = {}
    for tail in ("05", "01", "10"):
        cut = np.array([float(x["cut" + tail]) for x in row])
        winner[tail] = (values > cut[:, None]) & near
    out = []
    for j, x in enumerate(row):
        ok = winner["05"][j]
        fields = dict(source_id=sid, method=x["method"], ninner=int(sum(slices["inner"])))
        fields.update({k: int(ok[mask].sum()) for k, mask in slices.items()})
        fields.update(
            year01=int(winner["01"][j, core].sum()),
            year10=int(winner["10"][j, core].sum()),
            year_gain_over_free=int((ok[core] & ~winner["05"][1, core]).sum()),
            year_loss_vs_free=int((~ok[core] & winner["05"][1, core]).sum()),
        )
        out.append(fields)
    return out


def run(njobs, step):
    assert digest(HERE / "Protocol.md") == (HERE / "Protocol.sha256").read_text().split()[0]
    TARGET.mkdir(exist_ok=True)
    stars, series = read_fields()
    print("Unchanged field series", len(stars), flush=True)
    pool = None if njobs == 1 else ProcessPoolExecutor(max_workers=njobs)
    try:
        if step != "inject":
            cal = fit_calibrations(stars)
            rows = raw(stars, series, cal, pool)
            save(TARGET / "observed.tsv", rows)
            print("Withheld predictions and thresholds", len(rows), flush=True)
        if step != "raw":
            stream = read(TARGET / "observed.tsv")
            tab = {k: list(v) for k, v in itertools.groupby(stream, lambda r: r["source_id"])}
            assert list(tab) == list(stars)
            tasks = ((sid, series[sid], tab[sid]) for sid in stars)
            result = (
                map(recover, tasks) if pool is None else pool.map(recover, tasks, chunksize=5)
            )
            allrows = []
            for j, part in enumerate(result, 1):
                allrows += part
                if j % 100 == 0:
                    print("Injected", j, "of", len(stars), flush=True)
            assert len(allrows) == len(stars) * len(METHODS)
            save(TARGET / "recovered.tsv", allrows)
            print("Finished paired orbits", len(stars) * NS * 3, flush=True)
    finally:
        if pool is not None:
            pool.shutdown()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2, choices=range(1, 9))
    parser.add_argument("--step", choices=("raw", "inject", "all"), default="all")
    opt = parser.parse_args()
    run(opt.jobs, opt.step)
