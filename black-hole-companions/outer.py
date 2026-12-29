from model import *


def window(row):
    m, M, e, P = row.m1, row.m2, row.eccentricity, row.P
    a = ((m + M) * (P / 365.25) ** 2) ** (1 / 3)
    hill = 0.3 * a * (1 - e) * (m / (3 * M)) ** (1 / 3)
    ma = a / (2.8 * (1 + M / m) ** 0.4 * (1 + e) ** 0.4 / (1 - e) ** 1.2)
    return min(500.0, 365.25 * np.sqrt(min(hill, ma) ** 3 / (m + 0.3)))


def scan(i):
    f = Path("chain/" + i + ".npz")
    if not f.exists():
        return
    out = Path("outer/" + i + ".npz")
    if out.exists() and out.stat().st_mtime > f.stat().st_mtime:
        return
    row = df.loc[i]
    d = np.load("data/" + i + ".npz")
    z = np.load(f)
    t, s, c, r = d["A"].T
    Q = z["Q"]
    R = z["R"]
    pl = float(z["pl"])
    scale = max(1, np.sqrt(z["chi"]))
    # Mardling-Aarseth, circular outer orbit, plus a 3.5 a_inner buffer
    high = min(3652.5, np.ptp(t) * 1.5)
    if not np.isfinite(row.m2):
        return
    row = row.copy()
    row.m1 += row.m2
    low = 3.5**1.5 * row.P
    if high <= low or not pl > 0:
        return
    rng = np.random.default_rng(int(i) % 2147483647)
    freq = np.linspace(
        1 / high,
        1 / low,
        min(6400, 1 + int(np.ceil(3 * np.ptp(t) * (1 / low - 1 / high)))),
    )
    # Circular AL + RV search in a relaxed six-column linear space.
    H = np.stack([s, c, r], axis=1)
    H = H[:, np.any(H != 0, axis=0)]
    k = H.shape[1] * 2
    N = 128
    M = np.array([1, 10, 30, 70, 150, 300])
    mass = np.repeat(M, N) / 1047.35
    P = np.exp(rng.uniform(np.log(low), np.log(high), len(mass)))
    ci = rng.uniform(-1, 1, len(P))
    o = rng.uniform(0, 2 * pi, len(P))
    u = 2 * pi * t[:, None] / P + rng.uniform(0, 2 * pi, len(P))
    a = (P / 365.25) ** (2 / 3) * mass / (row.m1 + mass) ** (2 / 3)
    kw = 2 * pi * 4.74047 * a / (P / 365.25) * np.sqrt(1 - ci**2)
    X = (c[:, None] * np.cos(o) + s[:, None] * np.sin(o)) * pl * a + r[:, None] * kw
    Y = (s[:, None] * np.cos(o) - c[:, None] * np.sin(o)) * pl * a * ci
    inj = X * np.cos(u) + Y * np.sin(u)
    noise = rng.normal(size=(len(t), 1536 + len(P)))
    noise[:, 1536:] += inj / scale
    wild = rng.choice([-1.0, 1.0], (len(t), 512)) * R[:, None] / scale
    B = np.ascontiguousarray(np.c_[R / scale, noise, wild], dtype="f")
    peaks = np.zeros(B.shape[1])
    idx = np.zeros(len(peaks), int)
    spectrum = []
    for j in range(0, len(freq), 400):
        phase = 2 * pi * freq[j : j + 400, None] * t
        h = np.concatenate(
            [np.cos(phase)[:, :, None] * H, np.sin(phase)[:, :, None] * H], axis=2
        )
        h -= Q @ (Q.T @ h)
        U, S, _ = np.linalg.svd(h, full_matrices=False)
        U *= (S > S[:, :1] * 1e-8)[:, None, :]
        mat = np.ascontiguousarray(U.transpose(0, 2, 1).reshape(-1, len(t)), dtype="f")
        score = (mat @ B).reshape(len(h), k, -1)
        power = np.einsum("ijk,ijk->ik", score, score)
        spectrum.extend(power[:, 0])
        ix = power.argmax(0)
        p = power[ix, np.arange(len(ix))]
        idx[p > peaks] = j + ix[p > peaks]
        peaks = np.maximum(peaks, p)
    threshold = np.sort(peaks[1:1025])[-10]
    det = peaks > threshold
    pbest = 1 / freq[idx]
    correct = abs(pbest[1537:-512] / P - 1) < 0.05
    good = det[1537:-512] & correct
    np.savez_compressed(
        out,
        freq=freq,
        spectrum=spectrum,
        threshold=threshold,
        peaks=peaks,
        pbest=pbest,
        P=P,
        mass=mass,
        det=det,
        good=good,
    )
    print(
        i,
        row.origin,
        round(pbest[0], 4),
        round(peaks[0], 2),
        round(threshold, 2),
        det[-512:].mean(),
        good.reshape(-1, N).sum(1),
        flush=True,
    )


def work(i):
    try:
        scan(i)
    except Exception:
        traceback.print_exc()


if __name__ == "__main__":
    Path("outer").mkdir(exist_ok=True)
    with Pool(4) as pool:
        pool.map(work, df.index, chunksize=1)
