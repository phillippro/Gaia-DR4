"""Prepare compact tables for this review from the pinned public CLS I archive."""
import hashlib
import io
import sys
import tarfile
from pathlib import Path
import pandas as pd

src = Path(sys.argv[1])
if (
    hashlib.sha256(src.read_bytes()).hexdigest()
    != "cc9454a4914186030abedaf26f97eeed9b59f9d5a16cd71e3bce9f6082c442ad"
):
    raise ValueError("Use the pinned CLSI tar.gz in README")
data = Path("data")
data.mkdir(exist_ok=True)
earth = 317.8284065946748
pre = "completeness/recoveries_all/"
suf = "_recoveries.csv"
trials = []


def tab(t, f, cols, idx):
    return pd.read_csv(
        io.BytesIO(t.extractfile(f).read()),
        dtype={idx: str},
        usecols=cols.split(),
        float_precision="round_trip",
    )


with tarfile.open(src, "r|gz") as t:
    for f in t:
        fn = f.name.partition("/")[2]
        if fn == "legacy_tables/stellar_parameters.csv":
            stars = tab(t, f, "name mass_c mass_err_c fe_c logg_c", "name")
        if fn == "legacy_tables/planet_list.csv":
            signals = tab(
                t,
                f,
                "hostname status pl_index mass_med mass_minus mass_plus axis_med per_med per_minus per_plus e_med",
                "hostname",
            ).rename(columns={"hostname": "name"})
        if fn.startswith(pre) and fn.endswith(suf):
            x = tab(
                t, f, "inj_au rec_au inj_msini rec_msini inj_period rec_period recovered", "name"
            )
            assert len(x) == 1000 and x.recovered.dtype == bool
            x["name"] = fn[len(pre) : -len(suf)]
            trials.append(x)
d = pd.concat(trials, ignore_index=True)
assert len(stars) == 719 and len(d) == 719000 and len(signals) == 330
assert stars.name.is_unique and set(stars.name) == set(d.name)
d["inj_mass"] = d.pop("inj_msini") / earth
d["rec_mass"] = d.pop("rec_msini") / earth
d["p5"] = d.recovered & ((d.rec_period / d.inj_period - 1).abs() <= 0.05)
d = d[d.inj_mass.between(0.3, 13, inclusive="left") & d.inj_au.between(0.5, 10, inclusive="left")]
d = d[["name", "inj_mass", "inj_au", "recovered", "p5", "rec_mass", "rec_au"]]
stars.to_csv(data / "stars.csv", index=False)
signals.to_csv(data / "signals.csv", index=False)
from trial_bins import compress
compress(d, stars, pd.read_csv(data / "b3.csv"), data / "trial_cells.csv.gz")
print("CLS I: 719 stars, 719000 injections. Domain subset:", len(d))
