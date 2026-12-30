"""Directional control conditional on the 31 bright central scan patterns.

See Selection_plan.md for the retrospective design. This is a circular search
with surrogate cuts. No claim of reproducing Gaia's publication pipeline.
Run from the revision root with python3 -B extension/sign_selection.py.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS",
            "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import csv
import gzip
import sys
from pathlib import Path
from collections import defaultdict
from itertools import groupby
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
sys.path.insert(0, str(HERE.parent / "uniform"))
from select_stars import DATA, OUT, dump, save, digest, read, index
from projection import design, residual, projection, ellipse
from paired import GRID, annual, curves

SEED, N, BATCH = 2026123004, 4096, 256
BG = ("block", "gaussian", "block_orbit")
ARMS = ("zero", "training", "reversed")


def visits(ids):
    """Read the bundled compressed archive once, decoding only the desired stars."""
    keep = {s.encode("ascii") for s in ids}
    with gzip.open(DATA / "visits.tsv.gz", "rb") as f:
        fields = next(f).decode().rstrip().split("\t")
        selected = (row.decode() for row in f if row.partition(b"\t")[0] in keep)
        series = csv.DictReader(selected, fieldnames=fields, delimiter="\t")
        for sid, group in groupby(series, key=lambda r: r["source_id"]):
            yield sid, design(list(group))


def ortho(H):
    Q, R = np.linalg.qr(H, mode="reduced")
    assert np.min(np.abs(np.diagonal(R, axis1=-2, axis2=-1))) > 1e-10 * np.max(np.abs(R))
    return Q


def window_basis(Q, H):
    return np.ascontiguousarray(
        ortho(H - Q @ (Q.T @ H)).transpose(0, 2, 1).reshape(-1, Q.shape[0])
    )


class Search:
    """All designs and responses are whitened with the same fixed diagonal errors."""

    def __init__(self, d, plx):
        self.d, self.n, self.plx = d, len(d.t), plx
        self.X = X = d.X / d.sigma[:, None]
        self.nvis = int(1 + np.count_nonzero(np.diff(d.t) >= 4))
        t = ((d.t - d.t.mean()) / 365.25)[:, None]
        psi = np.arctan2(X[:, 0], X[:, 1])
        h3 = np.column_stack([np.sin(3 * psi), np.cos(3 * psi)]) / d.sigma[:, None]
        acc = np.c_[X, t**2 * X[:, :2]]
        jerk = np.c_[acc, t**3 * X[:, :2]]
        self.null = [ortho(H) for x in (X, acc, jerk) for H in (x, np.c_[x, h3])]
        self.H = H = curves(d.t, X)
        Q = self.null[0]
        self.basic, self.harm = [window_basis(q, H) for q in self.null[:2]]
        self.neg = residual(X, -1 / d.sigma)
        self.neg /= np.linalg.norm(self.neg)
        self.sign_coeff = np.einsum("pni,n->pi", H, self.neg)
        A = np.concatenate([np.broadcast_to(X, (len(GRID), self.n, 5)), H], axis=2)
        self.plus = Aplus = np.linalg.pinv(A, rcond=1e-12)
        assert np.max(np.abs(Aplus @ A - np.eye(9))) < 1.e-7
        self.cond = Aplus @ Aplus.transpose(0, 2, 1)
        f = 2*np.pi*(d.t - d.t.mean())[None, :, None] / GRID[:, None, None]**2
        dH = f * np.concatenate([H[:, :, 2:], -H[:, :, :2]], axis=2)
        self.u = Aplus @ dH
        self.perp = dH - A @ self.u
        self.logn = np.log(self.n)

    def errors(self, i, c, var):
        # Largest singular value of the 2x2 circular coefficient matrix.
        # Marginalize the linearized period column by a rank-one update.
        coeff = c[:, 5:]
        U, S, Vh = np.linalg.svd(coeff.reshape(-1, 2, 2), full_matrices=False)
        grad = (U[:, :, :1] @ Vh[:, :1, :]).reshape(-1, 4)
        a = S[:, 0]
        p = self.plx + c[:, 4]
        v = np.einsum("nij,nj->ni", self.u[i], coeff)
        res = np.einsum("nij,nj->ni", self.perp[i], coeff)
        den = (res * res).sum(1)
        if np.any(den <= 0):
            raise ArithmeticError("Unidentified period")
        cov = self.cond[i]
        pv = cov[:, 4, 4] + v[:, 4]**2 / den
        av = np.einsum("ni,nij,nj->n", grad, cov[:, 5:, 5:], grad)
        av += np.sum(grad * v[:, 5:], axis=1)**2 / den
        return a, p, np.sqrt(av * var), np.sqrt(pv * var)

    def score(self, Y):
        # Y has zero nominal sky motion. Restore the fiducial parallax to
        # the fitted increment when evaluating the two parallax-sensitive cuts.
        y = Y / self.d.sigma[:, None]
        norm = np.einsum("ij,ij->j", y, y)
        null = []
        for q in self.null:
            rss = norm - np.sum((q.T @ y)**2, axis=0)
            null.append(self.n * np.log(rss) + q.shape[1] * self.logn)
        fits = []
        for basis in (self.basic, self.harm):
            p = (basis @ y).reshape(len(GRID), 4, -1)
            energy = np.einsum("ijk,ijk->ik", p, p)
            k = np.argmax(energy, axis=0)
            fits.append((k, energy[k, np.arange(len(k))]))
        (i, gain), (j, _) = fits
        rss = norm - np.sum((self.null[0].T @ y)**2, axis=0) - gain
        assert np.min(rss) > 0 and np.min(gain) > 0
        c = np.einsum("kij,jk->ki", self.plus[i], y)
        a, plx, sa, sp = self.errors(i, c, rss / (self.n - 10))
        q = a / sa
        cw = np.sum(c[:, 5:] * self.sign_coeff[i], axis=1) / np.sqrt(gain)
        assert np.max(abs(cw)) <= 1 + 1e-9
        bic = (self.n * np.log(rss) + 10 * self.logn) < np.min(null, axis=0)
        freq = abs(1 / GRID[i] - 1 / GRID[j]) < .0015
        sym = (self.nvis >= 21) & bic & freq & (q > .5)
        mass = (365.25 / GRID[i])**2 * (a / plx)**3
        ok = sym & (plx / sp > 2) & (mass < .5)
        return SimpleNamespace(P=GRID[i], C=cw, q=q, sym=sym, ok=ok,
                               p=plx, a=a, sa=sa, sp=sp, rss=rss)

    def audit(self, Y):
        """Direct least-squares cross-checks and independent finite differences."""
        y = Y[:, :3]
        z = self.score(y)
        rev = self.score(-y)
        np.testing.assert_array_equal(z.P, rev.P)
        np.testing.assert_allclose(z.C, -rev.C, atol=1e-10)
        np.testing.assert_allclose(z.q, rev.q, rtol=1e-8)
        np.testing.assert_array_equal(z.sym, rev.sym)
        for k, P in enumerate(z.P):
            w = y[:, k] / self.d.sigma
            H = self.H[np.searchsorted(GRID, P)]
            A = np.c_[self.X, H]
            coeff = np.linalg.lstsq(A, w, rcond=None)[0]
            r = residual(self.X, H @ coeff[5:])
            rss = np.sum((w - A @ coeff)**2)
            np.testing.assert_allclose(rss, z.rss[k], rtol=1e-9)
            np.testing.assert_allclose(self.neg @ r / np.linalg.norm(r), z.C[k], atol=1e-8)
            dP = 0.0001
            lo, hi = curves(self.d.t, self.X, np.array([P-dP, P+dP]))
            J = np.c_[A, ((hi-lo) @ coeff[5:]) / (2*dP)]
            iJ = np.linalg.pinv(J)
            pars = coeff[5:]
            step = np.eye(4) * (1.e-5 * np.linalg.norm(pars))
            def axis(x):
                return np.linalg.norm(x.reshape(2, 2), ord=2)
            grad = np.array([(axis(pars+s)-axis(pars-s))/(2*np.linalg.norm(s)) for s in step])
            ds = np.sqrt(rss / (self.n-10))
            np.testing.assert_allclose(np.linalg.norm(iJ[4])*ds, z.sp[k], rtol=1e-5)
            np.testing.assert_allclose(np.linalg.norm(grad @ iJ[5:9])*ds, z.sa[k], rtol=1e-5)


def backgrounds(sid, d, star):
    rng = np.random.default_rng([SEED, int(sid)])
    R = np.c_[d.X, np.ones(len(d.t)), projection(d, star)] / d.sigma[:, None]
    assert np.linalg.matrix_rank(R) == 7
    rr = residual(R, d.y / d.sigma)
    _, grp = np.unique(d.group, return_inverse=True)
    size = (grp.max()+1, N)
    scale = np.sqrt((rr @ rr)/(len(d.t)-7))
    physical = scale * np.sqrt(len(d.t)/np.sum(d.sigma**-2))
    r = rr * d.sigma * np.sqrt(len(d.t)/(len(d.t)-7))
    block = r[:, None] * rng.choice([-1., 1.], size=size)[grp]
    yield block
    white = rng.standard_normal(block.shape) + rng.standard_normal(size)[grp]
    yield white * (scale * np.sqrt(0.5) * d.sigma[:, None])
    amplitude = physical * np.tile(np.array([.5, 1., 1.5, 2.]), N//4)
    period = rng.uniform(210, 510, N)
    ecc = rng.uniform(0, .6, N)
    ci = rng.uniform(-1, 1, N)
    node, omega, phase = rng.uniform(0, 2*np.pi, (3, N))
    x, y = ellipse(d.t[:, None]-d.t.mean(), period, ecc, -phase*period/(2*np.pi))
    a = x * np.cos(omega) - y * np.sin(omega)
    b = ci * (x * np.sin(omega) + y * np.cos(omega))
    motion = d.X[:, 0, None] * (a*np.sin(node) + b*np.cos(node))
    motion += d.X[:, 1, None] * (a*np.cos(node) - b*np.sin(node))
    yield block + motion * amplitude


def tally(search, Y):
    fits = [search.score(Y[:, start:start+BATCH]) for start in range(0, N, BATCH)]
    P, C, q, sym, ok = [np.concatenate([getattr(f, h) for f in fits])
                         for h in ("P", "C", "q", "sym", "ok")]
    assert len(P) == N and np.isfinite(q).all() and np.isfinite(C).all()
    center = annual(P)
    row = dict(trials=N)
    for name, mask in [
        ("peaks", center), ("symmetric", center & sym),
        ("year", center & ok), ("low", center & ok & (q < 5)),
        ("high", center & ok & (q >= 5)),
        ("short", (P < 310) & ok), ("long", (P >= 410) & ok),
    ]:
        row[name] = int(mask.sum())
        row[name+"_positive"] = int((mask & (C > 0)).sum())
    return row


def summarize(records):
    def stats(rows, label):
        a = [int(x[label]) for x in rows]
        k = [int(x[label+"_positive"]) for x in rows]
        rates = [u/v for u, v in zip(k, a) if v > 0]
        return dict(k=sum(k), n=sum(a), fraction=sum(k)/sum(a) if sum(a) else None,
                    contributing=len(rates),
                    mean_per_cadence=float(np.mean(rates)) if rates else None)
    output = {}
    for band in ("<4", "<3", "3-4"):
        out = output[band] = {}
        for bg in BG:
            out[bg] = {}
            for arm in ARMS:
                group = [r for r in records if (band == "<4" or r["band"] == band)
                         and r["background"] == bg and r["arm"] == arm]
                assert len(group) == {"<4":31, "<3":14, "3-4":17}[band]
                out[bg][arm] = dict(trials=sum(int(r["trials"]) for r in group))
                for key in ["peaks", "symmetric", "year", "low", "high", "short", "long"]:
                    out[bg][arm][key] = stats(group, key)
    return output


def real_sample():
    z = [v for v in read(OUT/"orbits.tsv") if float(v["G"]) < 4]
    summary = {}
    for label in ("year", "adjacent"):
        stars = [v for v in z if (v["interval"] == "year") == (label == "year")]
        def counts(rr):
            return [sum(float(v["C"]) > 0 for v in rr), len(rr)]
        summary[label] = dict(all=counts(stars),
                              lower=counts([v for v in stars if float(v["q"]) < 5]),
                              higher=counts([v for v in stars if float(v["q"]) >= 5]),
                              median_Q=float(np.median([float(v["q"]) for v in stars])))
    return summary


def run():
    plan = HERE / "Selection_plan.md"
    assert digest(plan) == (HERE / "Selection_plan.sha256").read_text().split()[0]
    targets = index(OUT / "bright31.tsv")
    roster = index(OUT / "roster.tsv")
    field = list(read(OUT / "field.tsv"))
    assert len(targets) == 31 and not set(targets).intersection(r["source_id"] for r in field)
    rec = []
    for i, (sid, d) in enumerate(visits(targets), 1):
        star = roster[sid]
        assert star["run"] == "supp" and star["interval"] == "year" and float(star["G"]) < 4
        assert len(d.t) == int(targets[sid]["visits"])
        band = star["band"]
        region = int(targets[sid]["region"])
        assert region == int(sid) >> 59
        m = float(np.median([float(r["offset"]) for r in field
                             if r["band"] == band and int(r["region"]) != region]))
        assert m < 0
        scan = Search(d, 1000 * float(star["parallax"]))
        for bg, Y in zip(BG, backgrounds(sid, d, star)):
            scan.audit(Y)
            for arm, delta in zip(ARMS, (0., m, -m)):
                row = tally(scan, Y + delta)
                rec.append(dict(source_id=sid, band=band, region=region,
                                visits=scan.n, visibility=scan.nvis, background=bg,
                                arm=arm, offset_uas=delta, **row))
        print(i, "of", len(targets), "cadences checked", flush=True)
    assert len(rec) == 31 * len(BG) * len(ARMS)
    assert {r["source_id"] for r in rec} == set(targets)
    result = summarize(rec)
    save(RESULTS/"sign_trials.tsv", rec)
    dump(RESULTS/"sign_selection.json", dict(
        design_sha256=digest(plan), seed=SEED, per_cadence=N,
        observed=real_sample(), simulations=result
    ))
    for bg in BG:
        for arm in ARMS:
            print(bg, arm, result["<4"][bg][arm]["year"])


if __name__ == "__main__":
    run()
