"""Southern TRAPPIST and SPECULOOS. Instrument-independent noise scenarios."""

from pathlib import Path
import sys

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent / "ngts"))
from visibility import calculate, EarthLocation, u, pd, np
from power_ngts import experiment

SITES = {
    "SPECULOOS-South": (-70.39057, -24.61596, 2490),
    "TRAPPIST-South": (-70 - 44 / 60, -29.25, 2400),
}


def run(source, label):
    lon, lat, h = SITES[label]
    loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    window = calculate(source, loc, np.arange(44, 110)).assign(site=label)
    window.to_csv(D / (label + ".csv"), index=False, float_format="%.9g")
    s = window.query(
        "alt_cut==30 and sun_cut==-15 and cycle in [44,45,47,50,63,65,68,71,89]"
    )
    print(
        s[
            [
                "cycle",
                "start_UTC",
                "end_UTC",
                "p_center",
                "p_full",
                "p_both_baselines",
                "mean_covered",
            ]
        ]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    out = []
    multi = []
    for noise in [1500, 2500, 4000]:
        r, b = experiment(source, s, loc, [1], noise)
        out.append(r.assign(site=label))
        multi.append(b.assign(site=label, white_ppm_min=noise))
    pd.concat(out).to_csv(D / (label + "_power.csv"), index=False, float_format="%.9g")
    pd.concat(multi).to_csv(
        D / (label + "_multi.csv"), index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    source = (
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
    for label in sys.argv[2:] or SITES:
        run(source, label)
