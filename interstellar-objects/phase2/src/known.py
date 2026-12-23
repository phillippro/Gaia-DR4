"""Check numbered and unnumbered objects against individual Gaia transits."""

from common import *
from joint import MU, planets
from fit import eph, tdb, K
from datetime import date
from functools import lru_cache
import ctypes as ct, subprocess, hashlib, gzip, requests


@lru_cache(None)
def unpack(d):
    return (
        date((ord(d[0]) - 55) * 100 + int(d[1:3]), int(d[3], 36), int(d[4], 36))
        - date(2010, 1, 1)
    ).days


def read():
    file = C / "MPCORB.DAT.gz"
    if not file.exists():
        url = "https://data.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz"
        with (
            requests.get(url, stream=True, timeout=240) as r,
            file.with_suffix(".partial").open("wb") as stream,
        ):
            r.raise_for_status()
            for block in r.iter_content(1024**2):
                stream.write(block)
        file.with_suffix(".partial").replace(file)
    h = hashlib.sha256(file.read_bytes()).hexdigest()
    out = []
    with gzip.open(file, "rt", encoding="latin-1") as f:
        for row in f:
            if len(row) < 104 or row[20] not in "IJK":
                continue
            try:
                nums = [
                    float(row[a:b])
                    for a, b in [
                        (26, 35),
                        (37, 46),
                        (48, 57),
                        (59, 68),
                        (70, 79),
                        (80, 91),
                        (92, 103),
                    ]
                ]
                out.append((row[:7].strip(), unpack(row[20:25]), *nums))
            except ValueError:
                continue
    print("source", len(out), h, flush=True)
    (O / "mpcorb_info.txt").write_text(
        f"Minor Planet Center MPCORB.DAT.gz\nSHA256 {h}\nparsed {len(out)}\n"
    )
    return pd.DataFrame(out, columns="name t m peri node inc e n a".split())


def basis(a):
    w, o, i = np.radians([a.peri, a.node, a.inc])
    c = np.cos
    s = np.sin
    A = np.column_stack(
        [
            c(o) * c(w) - s(o) * s(w) * c(i),
            s(o) * c(w) + c(o) * s(w) * c(i),
            s(w) * s(i),
        ]
    )
    D = np.column_stack(
        [
            -c(o) * s(w) - s(o) * c(w) * c(i),
            -s(o) * s(w) + c(o) * c(w) * c(i),
            c(w) * s(i),
        ]
    )
    E = np.radians(23.439291111)
    rot = np.array([[1, 0, 0], [0, c(E), s(E)], [0, -s(E), c(E)]])
    return A @ rot, D @ rot


def state(a, U, V, t, speed=False):
    q, e = a.a.to_numpy(), a.e.to_numpy()
    M = np.radians(a.m.to_numpy() + (t - a.t.to_numpy()) * a.n.to_numpy()) % (2 * np.pi)
    x = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(7):
        x -= (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
    y = np.sqrt(1 - e * e)
    p = (q * (np.cos(x) - e))[:, None] * U + (q * y * np.sin(x))[:, None] * V
    if not speed:
        return p
    v = ((-np.sin(x))[:, None] * U + (np.cos(x) * y)[:, None] * V) * (
        np.sqrt(K / q) / (1 - e * np.cos(x))
    )[:, None]
    return np.hstack((p, v))


def run():
    a = read()
    a = a[(a.t >= -8000) & (a.t < 6600) & (a.e < 1) & (a.a > 0)].copy()
    print("eligible", len(a), flush=True)
    U, V = basis(a)
    gaia = eph("gaia_sun")
    lib = C / "p2" / "orb.so"
    lib.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-fPIC",
            "-shared",
            str(P / "src" / "orbit_scan.cpp"),
            "-o",
            str(lib),
        ],
        check=True,
    )
    step = ct.CDLL(str(lib)).step
    step.argtypes = [
        ct.c_int,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ct.c_int,
    ] + [np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")] * 3
    step.restype = None
    os.chdir(B)
    tmin = int(min(a.t.min(), 2350)) - 3
    times = np.arange(tmin, 6604, 0.5)
    ephs = planets(times)
    bodies = np.ascontiguousarray(ephs(times))
    out = []
    for sid in ids:
        visits = sel[sel.source_id == sid]
        tm = tdb(visits.epoch.mean())
        center = vec(visits.ra.mean(), visits.dec.mean())
        rel = state(a, U, V, tm) - gaia(tm)
        keep = (rel @ center / np.linalg.norm(rel, axis=1)) > np.cos(np.radians(5))
        g = a[keep]
        t = g.t.to_numpy()
        st = state(g, U[keep], V[keep], t, True)
        st[:, :3] += ephs(t)[:, 0]
        st[:, 3:] += ephs(t, 1)[:, 0]
        st = np.ascontiguousarray(st)
        tend = int(np.round(tm))
        step(len(t), (t - tmin).astype(np.int32), tend - tmin, st, bodies, MU)
        q = st[:, :3] - ephs(tend)[0]
        acc = -K * q / np.linalg.norm(q, axis=1)[:, None] ** 3
        jerk = (
            -K
            * (
                st[:, 3:]
                - 3 * q * (st[:, 3:] * q).sum(1)[:, None] / (q * q).sum(1)[:, None]
            )
            / np.linalg.norm(q, axis=1)[:, None] ** 3
        )
        for row in visits.itertuples():
            tr = tdb(row.epoch)
            dt = tr - tend
            obs = gaia(tr) + ephs(tr)[0]
            for i in range(4):
                rel = (
                    st[:, :3]
                    + (st[:, 3:] + (acc * 0.5 + jerk * dt / 6) * dt) * dt
                    - obs
                )
                dt = (tr - tend - np.linalg.norm(rel, axis=1) / 173.14463267424)[
                    :, None
                ]
            u = rel / np.linalg.norm(rel, axis=1)[:, None]
            sep = np.linalg.norm(u - vec(row.ra, row.dec), axis=1) * 206264.806
            for ix in np.argsort(sep)[:5]:
                out.append(
                    [
                        sid,
                        row.tid,
                        row.visit,
                        len(g),
                        g.name.iloc[ix],
                        sep[ix],
                        np.degrees(np.arctan2(u[ix, 1], u[ix, 0])) % 360,
                        np.degrees(np.arcsin(u[ix, 2])),
                    ]
                )
            print(sid, row.visit, len(g), out[-5][4:6], flush=True)
    pd.DataFrame(
        out, columns="source_id tid visit tested mpc_packed sep ra dec".split()
    ).to_csv(R / "known.csv", index=False)


if __name__ == "__main__":
    run()
