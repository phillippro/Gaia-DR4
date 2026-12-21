from lc import *

for col in ["b", "pix"]:
    dat = []
    tim = []
    for s in S:
        a = np.load(f"s{s}.npz")
        t = a["t"]
        b = a[col]
        M = a["M"][:, :12]
        q = np.linalg.lstsq(M, b, rcond=None)[0]
        r = b - M @ q
        phase = ((t - Tc) / P + 0.5) % 1 - 0.5
        ix = np.floor(phase * 96 + 0.5).astype(int) % 96
        means = np.bincount(ix, r) / np.bincount(ix)
        H = mat(Tc + P * np.arange(96) / 96)
        means += H @ q
        dat.append(means)
        tim.append(
            [
                t.mean(),
                np.median(np.diff(t)),
                (
                    np.std(r) / sqrt(len(t) / 96)
                    if False
                    else np.std(r) * np.sqrt(96 / len(t))
                ),
                np.hypot(*q[2:4]),
            ]
        )
    np.savez("phase" + col + ".npz", d=dat, t=tim)
    print(np.round(tim, 4))
