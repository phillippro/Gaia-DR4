"""Reduce the public Table A.1 HIRES series and check units on contemporaneous CLS spectra."""
import argparse
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from kepler_fit import HD, INPUT, input_table

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/702/A68/tablea1&-out.all&-out.max=2000&Name=HD"


def prepare(folder, out, fetch):
    data = (
        pd.read_table(out / "rv.tsv", float_precision="round_trip")
        if (out / "rv.tsv").is_file()
        else input_table("rv")
    )
    reduced = []
    stats = []
    folder.mkdir(exist_ok=True, parents=True)
    for j, hd in enumerate(HD):
        path = folder / ("rvhi" + str(j))
        if fetch:
            subprocess.run(
                ["curl", "-fL", "--retry", "2", URL + str(hd), "-o", str(path)], check=True
            )
        x = pd.read_table(path, comment="#", dtype=str).iloc[2:]
        if set(x.Name.str.strip()) != {"HD" + str(hd)}:
            raise ValueError("Wrong name")
        df = (
            x["BJD RV e_RV RVcor e_RVcor CorV e_CorV S-value".split()]
            .astype(float)
            .sort_values("BJD")
        )
        if len(df) != [72, 75, 65][j] or not df.BJD.is_unique or not df.e_RVcor.gt(0).all():
            raise ValueError("Check the HIRES release")
        np.testing.assert_allclose(df.RV - df.CorV, df.RVcor, atol=0.00051)
        np.testing.assert_allclose(np.hypot(df.e_RV, df.e_CorV), df.e_RVcor, atol=0.0011)
        # 2004 detector change lies in a gap. CLS uses k before and j after.
        if df.BJD.between(2453200, 2453260).any():
            raise ValueError("Inspect HIRES change")
        df.insert(0, "hd", hd)
        df["tel"] = np.where(df.BJD < 2453230.0, "k", "j")
        u = data[data.hd == hd]
        df["later"] = df.BJD > u.jd.max()
        for name, r in df.groupby("tel"):
            t = u[u.tel == name]
            b = pd.merge_asof(
                t, r, left_on="jd", right_on="BJD", direction="nearest", tolerance=0.002
            ).dropna(subset=["RVcor"])
            back = pd.merge_asof(
                r, t, left_on="BJD", right_on="jd", direction="nearest", tolerance=0.002
            )
            b = b.merge(back[["BJD", "jd"]], on=["BJD", "jd"], validate="many_to_one")
            if not b.BJD.is_unique or not b.jd.is_unique:
                raise ValueError("Ambiguous time match")
            a, c = np.polyfit(b.mnvel, b.RVcor, 1)
            if hd != 26161 and abs(a - 1.0) > 0.02:
                raise ValueError("Inconsistent velocity scale")
            stats.append(
                dict(
                    hd=hd,
                    tel=name,
                    cls=len(t),
                    hires=len(r),
                    later=r.later.sum(),
                    matched=len(b),
                    slope=a,
                    intercept=c,
                    sd_difference=np.std(b.mnvel - b.RVcor, ddof=1),
                )
            )
        reduced.append(df)
    out.mkdir(exist_ok=True, parents=True)
    pd.concat(reduced).to_csv(out / "hires.tsv", sep="\t", index=False)
    pd.DataFrame(stats).to_csv(
        out / "hires_checks.tsv", sep="\t", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__)
    q.add_argument("folder", type=Path)
    q.add_argument("--out", type=Path, default=INPUT)
    q.add_argument("--fetch", action="store_true")
    prepare(**vars(q.parse_args()))
