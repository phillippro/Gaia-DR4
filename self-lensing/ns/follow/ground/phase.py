"""Recompute all nuisance offsets at each trial phase. No resampling of image noise."""

from audit import *

N = 800


def scan(z, tab, label):
    t = z.t.to_numpy()
    p, epoch, width = tab.P.to_numpy(), tab.tc.to_numpy(), tab.D_h.to_numpy() / 48
    box = np.zeros((len(t), N), dtype=np.int16)
    for i in range(0, len(t), 300):
        u = t[i : i + 300]
        phases = ((u[:, None] - epoch) / p) % 1
        start = np.ceil((phases - width / p) * N).astype(int) % N
        end = np.ceil((phases + width / p) * N).astype(int) % N
        row = N * np.arange(len(u))[:, None]

        def hist(a):
            return np.bincount((a + row).ravel(), minlength=N * len(u)).reshape(
                len(u), N
            )

        delta = hist(start) - hist(end)
        delta[:, 0] = np.sum(np.minimum(phases, 1 - phases) < width / p, axis=1)
        box[i : i + 300] = np.cumsum(delta, axis=1)
    assert np.array_equal(box[:, 0] / len(tab), z.h.to_numpy())
    # Check three nonzero shifts via brute force.
    for j in [1, N // 2, N - 1]:
        u = t[::100]
        dt = (u[:, None] - epoch - p * j / N + p / 2) % p - p / 2
        assert np.array_equal((abs(dt) < width).sum(1), box[::100, j])
    rows = []
    g = pd.factorize(z.grp)[0]
    w = 1 / z.sigma.to_numpy() ** 2

    y = z.y.to_numpy()
    for j in range(N):
        k = np.rint((t - tab.tc.median()) / tab.P.median() - j / N).astype(int)
        k -= 2 * (k.min() // 2)
        grp = (1 + max(g)) * k + g
        sw = np.bincount(grp, w)

        def project(v):
            return v - (np.bincount(grp, w * v) / np.maximum(sw, 1e-30))[grp]

        h = box[:, j] / len(tab)
        a = project(h)
        b = project(y)
        q = np.bincount(k, w * a * b) / np.sum(w * a * a)
        hi = np.bincount(grp, 1.0 * (h >= 0.5), minlength=len(sw))
        lo = np.bincount(grp, 1.0 * (h < 0.05), minlength=len(sw))
        valid = (hi[grp] > 0) & (lo[grp] > 0)
        effects = np.bincount(k, w * a * b * valid)
        npairs = np.count_nonzero(effects)
        pos = (effects > 0).sum()
        rows.append(
            dict(
                sample=label,
                index=j,
                phase=j / N,
                offset_h=(j if j <= N // 2 else j - N) * 24 * tab.P.median() / N,
                cycles=npairs,
                n_positive=pos,
                sign_z=(2 * pos - npairs) / np.sqrt(npairs),
                A_ppm=q.sum(),
                score=q.sum() / np.linalg.norm(q),
                even=q[::2].sum() / np.linalg.norm(q[::2]),
                odd=q[1::2].sum() / np.linalg.norm(q[1::2]),
            )
        )
    return pd.DataFrame(rows)


def main():
    tab = pd.read_csv(B1)
    rows = []
    for kind, label in [("", "direct"), ("sub", "sub_ref")]:
        d = scan(template(read(STARS[0], kind), tab), tab, label)
        rows.append(d)
        out = d[np.minimum(d["index"], N - d["index"]) >= N * 0.02]
        print(
            label,
            len(out),
            d.iloc[0].to_dict(),
            out.score.max(),
            (out.score >= d.score[0]).sum(),
            (out.sign_z >= d.sign_z[0]).sum(),
        )
        print(d.nlargest(5, "score").to_string(index=False))
    save("phase", pd.concat(rows))


if __name__ == "__main__":
    main()
