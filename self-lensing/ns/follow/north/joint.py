"""TIC 119830871. Multi-longitude schedules on the same posterior samples."""

from visibility import SITES, STAR, pd, np, Time, u, EarthLocation, Path
import sys

D = Path(__file__).resolve().parent


def plan(draws, nights):
    d = pd.read_csv(draws)
    c = d.b.values < 1
    w = d.wt.values / d.wt.sum()
    cross = w @ c
    frame = pd.read_csv(D / "windows.csv")
    sites = {tag: (lon, lat, h) for tag, lon, lat, h, _ in SITES}
    sites["Lenghu"] = (93.8961, 38.6068, 4200)
    first = frame.query("cycle in [346,349] and site!='SAINT-EX' and p_full>0.1")
    second = pd.read_csv(nights).query("cycle in [347,350]").assign(site="Lenghu")
    times = []
    seen = {}
    for row in pd.concat([first, second]).itertuples():
        x, y, h = sites[row.site]
        loc = EarthLocation.from_geodetic(x * u.deg, y * u.deg, h * u.m)
        t = (
            Time([row.start_UTC, row.end_UTC], scale="utc", location=loc)
            + [30, -30] * u.min
        )
        a, b = (t.tdb + t.light_travel_time(STAR)).jd - 2457000
        tc = d.tc.to_numpy() + d.P.to_numpy() * row.cycle
        width = d.duration_h.to_numpy() / 48
        m = c & (tc - width >= a) & (tc + width <= b)
        p = w @ m
        assert (
            abs(p - (row.p_full_TESS if row.site == "Lenghu" else row.p_full)) < 0.0002
        )
        seen[(row.cycle, row.site)] = m
        j = np.argsort(tc[c])
        weights = w[c][j]
        q = np.interp(
            [0.025, 0.16, 0.50, 0.84, 0.975],
            (np.cumsum(weights) - weights / 2) / cross,
            tc[c][j],
        )
        origin = Time(q + 2457000, format="jd", scale="tdb", location=loc)
        z = origin
        for _ in range(3):
            z = origin - z.light_travel_time(STAR)
        stamps = [e.replace("T", " ")[:16] for e in (z.utc + 30 * u.s).isot]
        times.append(
            dict(
                site=row.site,
                cycle=row.cycle,
                p_coverage=p,
                p_cond=p / cross,
                **dict(zip(["q025", "q16", "q50", "q84", "q975"], stamps))
            )
        )
    a = pd.DataFrame(times)
    a.to_csv(D / "centers_utc.csv", index=False, float_format="%.10g")
    print(a.to_string(index=False))
    results = []
    for label, allowed in [
        ("Lenghu", ["Lenghu"]),
        ("SPECULOOS", ["SPECULOOS-N"]),
        ("TRAPPIST", ["TRAPPIST-N"]),
        ("SPECULOOS+Lenghu", ["SPECULOOS-N", "Lenghu"]),
        ("TRAPPIST+Lenghu", ["TRAPPIST-N", "Lenghu"]),
        ("both_north", ["SPECULOOS-N", "TRAPPIST-N"]),
        ("all", list(sites)),
    ]:
        unique = {k for k, s in seen if s in allowed}
        n = np.sum(
            [
                np.logical_or.reduce(
                    [m for (j, s), m in seen.items() if j == k and s in allowed]
                )
                for k in unique
            ],
            axis=0,
        )
        results.append(
            dict(
                sites=label,
                n_cycles=len(unique),
                p_ge1=w @ (n >= 1),
                p_ge2=w @ (n >= 2),
                p_ge1_cond=w @ (n >= 1) / cross,
                p_ge2_cond=w @ (n >= 2) / cross,
            )
        )
    a = pd.DataFrame(results)
    print(a.to_string(index=False))
    a.to_csv(D / "joint.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    plan(
        sys.argv[1],
        sys.argv[2] if len(sys.argv) > 2 else D.parents[1] / "tic/results/nights.csv",
    )
