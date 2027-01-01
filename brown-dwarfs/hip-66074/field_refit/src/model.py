"""Thin C++ interface and benchmark, no MCMC-specific code."""
import ctypes as ct, os, time
import numpy as np
from measurements import inputs, P, O, read, D, yr, mas
from measurements import vunit

T = 2 * np.pi
MJ = 1047.35
PN = "ma mb gamma dv z PA eA MA wA cosA OmA ampA PB eB MB wB cosB OmB ampB beta j0 j1 j2 j3 j4 even odd grid betaExt bis".split()
OUT = (
    "joint wide sky rv chi_sky zenergy ld "
    "aw ew qw rwide vwide vescape qmin plxB z dv rx ry rz vx vy vz cx cy cz cvx cvy cvz "
    "m2A arelA a1A KA photoA fA m2B arelB a1B KB photoB fB mtot fwide iw acc3d0 acc_sky Pw "
    "xa ya muxA muyA colA xb yb muxB muyB colB plxA "
    "chi0 chi1 chi2 chi3 chi4 zero0 zero1 zero2 zero3 zero4 ll0 ll1 ll2 ll3 ll4 "
    "kp_pred kp_chi kp_ll bend1 MtA MtB tB"
).split()
assert len(OUT) == 80 and len(PN) == 30


def ptr(q):
    return q.ctypes.data_as(ct.POINTER(ct.c_double)) if q is not None else None


def arr(q):
    return np.ascontiguousarray(q, dtype=np.float64)


dll = ct.CDLL(str(P / "tmp/fit.so"))
current = None


class Model:
    def __init__(self, s, threads=1, bp=0.35, kpm="contrast", diagnostic=0, **kw):
        assert diagnostic in (0, 1, 2, 3, 4)
        self.diagnostic = diagnostic
        self.bp = float(bp)
        self.kpm = kpm
        assert 0.0 < self.bp <= 1.0 and kpm in ("contrast", "joint")
        self.s = s
        self.d = inputs(s, **kw)
        self.threads = int(threads)
        d = self.d
        self.n = len(d["observations"])
        self.nr = len(d["rv"])
        self.k = len(d["scales"])
        self.load()

    def load(self):
        global current
        d = self.d
        b = [
            arr(q)
            for q in [
                np.c_[d["observations"], d["observer"]],
                d["matrices"],
                d["b0"],
                d["H"],
                d["rotation"],
                d["rv"],
            ]
        ]
        profile = arr(d["profile"])
        assert self.n <= 400 and self.nr <= 200 and self.k <= 16
        assert all(np.isfinite(a).all() for a in b)
        assert (
            dll.load_data(
                int(self.s == "c"),
                self.n,
                self.nr,
                self.k,
                ct.c_double(d["kpic"]),
                *map(ptr, b),
                len(profile),
                ptr(profile),
            )
            == 1
        )
        dll.configure.restype = None
        dll.configure(ct.c_double(self.bp), int(self.kpm == "joint"))
        if self.diagnostic:
            dll.diagnostic_channel.restype = None
            dll.diagnostic_channel(self.diagnostic)
        current = self

    def run(self, p, z=None, mode=0, aux=False, resid=False, over=None):
        if current is not self:
            self.load()
        p = arr(np.atleast_2d(p))
        n = len(p)
        assert p.shape == (n, 30)
        assert mode in range(4)
        if mode > 0:
            z = arr(np.atleast_2d(z))
            assert z.shape == (n, 11)
        if mode == 3:
            over = arr(np.atleast_2d(over))
            assert over.shape == (n, self.n + self.nr)
        ll = np.empty(n)
        v = np.empty((n, 80)) if aux else None
        res = np.zeros((n, 2 * self.n + self.nr)) if resid else None
        ncpu = min(self.threads, max(1, n // 48))
        dll.evaluate(n, ncpu, mode, *map(ptr, (p, z, ll, v, res, over)))
        if aux or resid:
            return ll, v, res
        return ll


def bfit(mod):
    a = mod.d["observations"]
    t, u, v, pf, co, y = a[a[:, 0] == 1, 1:].T
    xy = a[:, 0] == 1
    sig = np.sqrt(np.diag(mod.d["covariance"][0])[xy])
    f = 0.88158803635
    e = 0.7164138881416
    P = 1544.08983981
    m = T * (t * yr / P + f)
    E = m.copy()
    for _ in range(18):
        E -= (E - e * np.sin(E) - m) / (1.0 - e * np.cos(E))
    x = np.cos(E) - e
    z = np.sin(E) * np.sqrt(1.0 - e * e)
    H = np.c_[u, v, u * t, v * t, co, x * v, z * v, x * u, z * u]
    out = np.linalg.lstsq(H / sig[:, None], (y - 28.19565 * pf) / sig, rcond=None)[0]
    g, h, j, l = out[5:]
    A = np.arctan2(j - h, g + l)
    B = np.arctan2(j + h, g - l)
    node = 0.5 * (A + B)
    w = 0.5 * (A - B)
    if node < 0:
        node += np.pi
        w += np.pi
    return [P, e, f * T, w, -0.21608505, node, 49.0]


def start(mod):
    a = np.zeros(30)
    if mod.s == "c":
        a[:5] = [0.48, 35.0, 31100.0, 540.0, -13.0]
        a[5:12] = [35.0, 0.2, 1.0, -0.5, 0.25, 2.0, 0.04]
        P = 171.11212296020148
        a[12:19] = [
            P,
            0.26853,
            (4.70639259522 + T * (mod.d["ref"] - 2460230.86896421) / P) % T,
            -2.787998278,
            0.4,
            1.0,
            318.4787,
        ]
        a[20:23] = [1400.0, 50.0, 20.0]
        a[25:28] = [-0.05, -0.42, min(4, mod.k - 1)]
    else:
        a[:5] = [0.705, 78.0, -30800.0, 0.0, 0.0]
        P = 331.53287518
        a[5:12] = [
            P,
            0.945941,
            (T * (mod.d["ref"] - 2459962.59392) / P) % T,
            np.deg2rad(208.97),
            0.35,
            3.0,
            84.32,
        ]
        a[12:19] = bfit(mod)
        a[19] = a[28] = 0.055
        a[20:25] = [150.0, 5.64, 2.76, 3.0, 0.61]
    return a


if __name__ == "__main__":
    for s in ["c", "g"]:
        m = Model(s)
        p = start(m)
        print("initial", s, np.round(p, 5), flush=True)
        for mode in (0, 1):
            ll, r, vals = m.run(p, np.zeros(11), mode, True, True)
            d = dict(zip(OUT, r[0]))
            print("Mode", mode, ll, np.round(r[0, :17], 4))
            print(
                "Beta",
                np.round(r[0, 47:58], 6),
                "RV",
                np.round(r[0, 58:63], 2),
                np.round(r[0, 73:76], 3),
            )
            tag = np.array(m.d["tags"])
            z = vals[0, m.n : 2 * m.n]
            print(
                "chi", [(t, round(z[tag == t] @ z[tag == t], 2)) for t in sorted(set(tag))], flush=True
            )
            for nt in [1, 4]:
                m.threads = nt
                x = np.tile(p, (2000, 1))
                t = time.perf_counter()
                l = m.run(x, np.zeros((len(x), 11)), mode)
                assert np.ptp(l) == 0.0 and l[0] == ll[0] and l[0] > -1.0e10
                print(
                    "threads", nt, "us", round(1.0e6 * (time.perf_counter() - t) / len(x), 1), flush=True
                )
