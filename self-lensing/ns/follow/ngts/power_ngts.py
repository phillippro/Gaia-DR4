"""Power of a fixed weighted B1 shape. Any detected segment counts in this experiment."""

from visibility import *
from scipy.special import ndtr, ndtri

sys.path.insert(0, str(D.parent / "tianyu"))
from power import whiten, inject


def experiment(source, table, site=site, n_tels=(1, 4, 8, 12), sigma=7500):
    d = pd.read_csv(source)
    rows = []
    blocks = {}
    for a in table.itertuples():
        m = round(
            (pd.Timestamp(a.end_UTC) - pd.Timestamp(a.start_UTC)).total_seconds() / 60
        )
        t = Time(a.start_UTC, scale="utc", location=site) + np.arange(m + 1) * u.min
        b = (t.tdb + t.light_travel_time(target)).jd - 2457000
        tc = d.tc.values + d.P.values * a.cycle
        half = d.D_h.values / 48
        full = (tc - half >= b[0]) & (tc + half <= b[-1])
        assert abs(full.mean() - a.p_full) < 1e-8
        times = (b - b[0]) * 1440
        shape = inject(
            (tc - b[0]) * 1440,
            np.stack([times[:-1], times[1:]], axis=1),
            d.D_h.values * 60,
            d.b.values,
            d.u.values,
            np.ones(len(tc)),
        )
        mid = (times[:-1] + times[1:]) / 2
        h = shape * d.peak_phys.to_numpy()[:, None]
        model = h.mean(0)
        for tel in n_tels:
            white = sigma / np.sqrt(tel)
            for red in [300, 600]:
                W = whiten(mid, white, red)
                for degree in [1, 2]:
                    if degree == 2:
                        q = (mid - mid.mean()) ** 2 @ W
                        q /= np.linalg.norm(q)
                        W = W - np.outer(W @ q, q)
                    v = model @ W
                    filt = W @ v / np.linalg.norm(v)
                    score = h @ filt
                    strength = shape @ filt
                    power = lambda x: ndtr(x - ndtri(0.99)).mean()
                    blocks.setdefault((tel, red, degree), {})[a.cycle] = (
                        np.linalg.norm(v),
                        score,
                        strength,
                    )
                    rows.append(
                        dict(
                            cycle=a.cycle,
                            center_UTC=a.center_UTC,
                            start_UTC=a.start_UTC,
                            end_UTC=a.end_UTC,
                            telescopes=tel,
                            white_ppm_min=white,
                            common_ppm=red,
                            baseline_degree=degree,
                            p_center=a.p_center,
                            p_full=a.p_full,
                            p_both=a.p_both_baselines,
                            p_positive_B1=power(score),
                            p_positive_3k=power(3000 * strength),
                            p_positive_7k=power(7000 * strength),
                            p_positive_10k=power(10000 * strength),
                            score50_B1=np.median(score),
                        )
                    )
    joint = []
    for group, series in blocks.items():
        for cycles in [(47, 50, 65), (47, 68), (47, 68, 89), (47, 50, 65, 68, 71, 89)]:
            w, x, y = zip(*(series[c] for c in cycles))
            # Independent noise across nights, same orbital sample, separate baseline fits.
            a = np.asarray(w) / np.linalg.norm(w)
            joint.append(
                dict(
                    cycles="+".join(str(i) for i in cycles),
                    telescopes=group[0],
                    common_ppm=group[1],
                    baseline_degree=group[2],
                    p_positive_B1=power(a @ np.stack(x)),
                    p_positive_7k=power(7000 * (a @ np.stack(y))),
                )
            )
    return pd.DataFrame(rows), pd.DataFrame(joint)


def main(source):
    table = pd.read_csv(D / "visibility.csv").query(
        "alt_cut==30 and sun_cut==-15 and cycle in [44,45,47,50,63,65,68,71,89]"
    )
    r, joint = experiment(source, table)
    joint.to_csv(D / "combined.csv", index=False, float_format="%.9g")
    r.to_csv(D / "power.csv", index=False, float_format="%.9g")
    print(
        r.query("common_ppm==300 and baseline_degree==1 and telescopes in [1,4,8]")[
            [
                "cycle",
                "telescopes",
                "p_center",
                "p_full",
                "p_both",
                "p_positive_B1",
                "p_positive_7k",
            ]
        ].round(4)
    )


if __name__ == "__main__":
    main(
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
