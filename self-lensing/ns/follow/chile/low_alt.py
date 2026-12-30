"""Off-axis check only. The northern sites cannot reach 30 deg for TIC 52869343."""

from pathlib import Path
import sys

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent / "ngts"))
from visibility import calculate, EarthLocation, u, pd

sites = {
    "SPECULOOS-North": (-16.5114, 28.3004, 2440),
    "TRAPPIST-North": (-7.8664, 31.2061, 2751),
}
if __name__ == "__main__":
    path = (
        sys.argv[1]
        if len(sys.argv) > 1
        else D.parents[2] / "pair/results/posterior_B1.csv.gz"
    )
    data = []
    for name, (lon, lat, h) in sites.items():
        obs = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
        w = calculate(path, obs, [44, 45, 47, 50, 65, 66, 68, 71, 87, 89]).assign(
            site=name
        )
        assert w[w.alt_cut == 30].p_any.max() == 0
        data.append(w)
    r = pd.concat(data)
    r.to_csv(D / "low_alt.csv", index=False, float_format="%.9g")
    print(r.query("p_center>0.5").round(4).to_string(index=False))
