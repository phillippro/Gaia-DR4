"""Export site-level visibility, with forecast-conditioned duty and planned time."""

from campaign import D, np, pd
from pathlib import Path


def build():
    windows = pd.read_csv(D / "windows.csv")
    r = pd.read_csv(D / "recovery.csv").query(
        "signal=='physical' and order=='fixed' and omit=='none' and mode=='base'"
    )
    ranks = {(x.target, int(x.new_cycle)): x.budget for x in r.itertuples()}
    result = []
    for k, x in windows.iterrows():
        t = x.target
        j = x.cycle
        if (t, j) not in ranks or x.moon_block:
            continue
        path = f'cache/{t}_base_{j}_{x["index"]}_stat.npy'
        if not Path(path).exists():
            continue
        s = np.load(path)
        take = (s[:, 8] == k) & (s[:, 1] > 0)
        if not take.any():
            continue

        def bj(s):
            return (pd.Timestamp(s) + pd.Timedelta(hours=8)).strftime("%Y-%m-%d %H:%M")

        result.append(
            dict(
                TIC=119830871 if t == "N" else 52869343,
                cycle=j,
                priority=ranks[t, j],
                instrument=x.instrument,
                site=x.site,
                prior_conjunction_UTC=x.center_UTC,
                visible_start_UTC=x.start_UTC,
                visible_end_UTC=x.end_UTC,
                prior_conjunction_Beijing=bj(x.center_UTC),
                visible_start_Beijing=bj(x.start_UTC),
                visible_end_Beijing=bj(x.end_UTC),
                p_request=take.mean(),
                p_request_and_open=(take * s[:, 2]).mean(),
                median_requested_min_if_triggered=np.median(s[take, 4]),
                expected_requested_hours=(s[:, 4] * take).mean() / 60,
                weather_p=x.weather_p,
                moon_illum=x.illum,
                white_1min_before_moon_ppm=x.white,
                red_ppm=x.red,
                target_fraction=x.dilution,
            )
        )
    df = pd.DataFrame(result).sort_values(
        ["prior_conjunction_UTC", "instrument", "visible_start_UTC"]
    )
    for t, g in r.groupby("target"):
        a = df[df.TIC == (119830871 if t == "N" else 52869343)]
        assert np.isclose(a.expected_requested_hours.sum(), g.avg_unit_hours.max())
        assert np.isclose(a.p_request.sum(), g.avg_unit_requests.max())
    df.to_csv(D / "Gaia_SL_Network_2027.csv", index=False, float_format="%.7f")
    print(
        df[
            [
                "cycle",
                "priority",
                "instrument",
                "visible_start_UTC",
                "visible_end_UTC",
                "p_request",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    build()
