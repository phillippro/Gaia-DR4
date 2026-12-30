"""Prospective single, pre-registered positive test at the B1 ephemeris, not data."""

from calendar_b1 import *
from scipy.special import ndtr, ndtri

sys.path.insert(0, str(D.parent / "tianyu"))
from power import inject, whiten


def trial(source):
    d = pd.read_csv(source)
    lon, lat, h = sites["CPT"]
    site = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    block = pd.read_csv(D / "southern.csv").query("site=='CPT' and cycle==45").iloc[0]
    t = Time(block.start_UTC, location=site, scale="utc") + np.arange(361) * u.min
    assert abs((t[-1] - Time(block.end_UTC, scale="utc")).sec) < 0.1
    bjd = (t.tdb + t.light_travel_time(T)).jd - 2457000
    center = d.tc.values + 45 * d.P.values
    width = d.D_h.values * 60
    mask = ((center - bjd[0]) * 1440 >= width / 2 + 30) & (
        (bjd[-1] - center) * 1440 >= width / 2 + 30
    )
    assert abs(mask.mean() - block.p_block_given_B1) < 1e-8
    time = (bjd - bjd[0]) * 1440
    edges = np.stack([time[:-1], time[1:]], axis=1)
    amps = d.peak_phys.to_numpy()
    unit = inject(
        (center - bjd[0]) * 1440,
        edges,
        width,
        d.b.to_numpy(),
        d.u.to_numpy(),
        np.ones(len(d)),
    )
    signal = unit * amps[:, None]
    template = signal.mean(axis=0)
    template /= template.max()
    results = []
    for white, red in [
        (1000, 100),
        (2000, 300),
        (4000, 600),
        (6000, 1000),
        (10000, 1500),
    ]:
        for quad in [False, True]:
            W = whiten(np.arange(360.0), white, red)
            if quad:
                q = (time[:-1] - 180) ** 2 @ W
                q /= np.linalg.norm(q)
                W = W - np.outer(W @ q, q)
            a = template @ W
            err = 1 / np.linalg.norm(a)
            projection = W @ a * err
            # Detections from the integrated Gaussian survival function of the normalized filter.
            for peak in (0.0, -1.0, 3000.0, 7000.0, 10000.0):
                score = (signal if peak < 0 else unit * peak) @ projection
                power = ndtr(score - ndtri(0.99))
                results.append(
                    dict(
                        white_ppm=white,
                        red_ppm=red,
                        polynomial=1 + int(quad),
                        model="B1" if peak == -1 else "peak_" + str(int(peak)),
                        n=len(d),
                        p_full=mask.mean(),
                        se_template_ppm=err,
                        median_score=np.median(score),
                        p_positive=power.mean(),
                        p_positive_and_full=(power * mask).mean(),
                        p_positive_if_full=power[mask].mean(),
                    )
                )
    z = pd.DataFrame(results)
    z.to_csv(D / "power.csv", index=False, float_format="%.9g")
    print(
        z.pivot_table(
            index=["white_ppm", "red_ppm", "polynomial"],
            columns="model",
            values="p_positive_if_full",
        ).to_string()
    )


if __name__ == "__main__":
    trial(
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
