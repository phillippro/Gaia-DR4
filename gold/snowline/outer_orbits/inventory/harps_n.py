"""Independent instrument check on HD 72659 in the GAPS appendix. Retain every numeric row."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tarfile

import numpy as np
import pandas as pd
from five_model import INPUT, OUT, System, orbital_xy, data
from forecast_rv import get_draws
from posterior import write, quant

HASH = "d492f3794e5f303f933ef97531027f5554ea140529cc7ed282a712370795c626"
URL = "https://arxiv.org/src/2507.19063v2"


def reduce(source, out, download=False):
    if download:
        subprocess.run(["curl", "-fL", URL, "-o", str(source)], check=True)
    with tarfile.open(source) as z:
        a = z.extractfile("Main.tex").read()
    if sha256(a).hexdigest() != HASH:
        raise ValueError("Check GAPS manuscript")
    text = a.decode("latin1").split(r"\label{tab:hd72659_timeseries}")[1]
    # The table spans two sections. Retain all seven numeric fields.
    both = text.split(r"\label{tab:continued}")
    sections = both[0].split(r"\end{tabular}")[0] + "\n" + both[1].split(r"\end{tabular}")[0]
    rows = []
    for line in sections.splitlines():
        if re.match(r"\s*[56]\d{4}\.", line):
            rows.append([float(k.strip()) for k in line.split("\\")[0].strip().split("&")])
    q = pd.DataFrame(rows, columns=["jd", "rv", "sigma", "S", "Serr", "BIS", "BISerr"])
    if len(q) != 91 or not q.jd.is_unique or q.sigma.max() > 2.0 or q.sigma.min() <= 0.0:
        raise ValueError("Investigate changes in HARPS-N visits")
    np.testing.assert_allclose(q.jd.iloc[[0, -1]], [56295.7024, 60046.4007], rtol=0.0, atol=1.0e-6)
    # Corresponds to January 2013 through April 2023 in the observing log.
    # The typeset time origin in the appendix has an extra zero.
    q["jd"] += 2400000.0
    q.insert(0, "hd", 72659)
    q.insert(1, "tel", "harps_n")
    q["source"] = "GAPS"
    if q.jd.between(2459656.0, 2459658.0).any():
        raise ValueError("Review March 2022 dates")
    out.mkdir(exist_ok=True, parents=True)
    q.to_csv(out / "harps_n.tsv", sep="\t", index=False)
    print(len(q), q.jd.min(), q.jd.max(), q.sigma.median(), q.sigma.max())


def prediction(folder, out):
    a = data("harps_n").sort_values("jd")
    jd = a.jd.to_numpy()
    b = data("velocities").query("hd==72659")
    if set(a.tel) & set(b.tel):
        raise ValueError("Instrument leakage")
    y = a.rv.to_numpy()
    err = a.sigma.to_numpy()
    p = np.vstack(get_draws(folder, "joint", 72659))
    x = p.T[:, :, None]
    model = orbital_xy(jd[None, :], x)[2] + orbital_xy(jd[None, :], x[7:])[2]
    # Differences of group means eliminate the arbitrary new instrumental offset.
    # Test both quartiles and the visits after the last date of the original set.
    delta = y - model
    results = []
    n = len(y)
    m = n // 4
    index = np.arange(n)
    for case, start, stop in [
        ("quartiles", index < m, index >= n - m),
        ("later", index < m, jd > b.jd.max()),
        ("middle", index < m, (index >= n // 2 - m // 2) & (index < n // 2 + m // 2)),
    ]:
        if not stop.any() or np.any(start & stop):
            raise ValueError("Check ordering")
        coef = stop / stop.sum() - start / start.sum()
        v = model @ coef
        observation = float(y @ coef)
        for extra in (1.0, 2.0, 3.0, 6.0):
            s = np.sqrt((extra ** 2 + err ** 2) @ (coef * coef))
            rng = np.random.default_rng(2026122425)
            dist = v + s * rng.normal(size=len(p))
            results.append(
                dict(
                    test=case,
                    before=int(start.sum()),
                    after=int(stop.sum()),
                    last_original=b.jd.max(),
                    extra=extra,
                    days_first=jd[start].mean(),
                    days_second=jd[stop].mean(),
                    observed=observation,
                    cdf=np.mean(dist <= observation),
                    **quant(dist)
                )
            )
    records = []
    # Residuals for illustration. Remove an unknown constant from each curve.
    q = delta - delta.mean(axis=1, keepdims=True)
    for i in range(n):
        records.append(
            dict(
                jd=jd[i],
                observed=y[i] - y.mean(),
                sigma=err[i],
                residual=np.median(q[:, i]),
                **quant(model[:, i] - model.mean(axis=1))
            )
        )
    # The unknown offset is common to all dates on this instrument.
    # Centre every forecast using the observed schedule, including in gaps.
    zero = model.mean(axis=1, keepdims=True)
    days = np.linspace(jd[0], jd[-1], 161)
    lines = []
    for k in range(0, len(days), 8):
        t = days[None, k : k + 8]
        u = orbital_xy(t, x)[2] + orbital_xy(t, x[7:])[2] - zero
        for d, b in zip(t.ravel(), u.T):
            lines.append(dict(jd=d, **quant(b)))
    for j in [0, -1]:
        for key in ("p025", "p50", "p975"):
            np.testing.assert_allclose(records[j][key], lines[j][key], atol=1.0e-9)
    write(lines, "gaps_grid", out)
    write(results, "gaps_prediction", out)
    write(records, "gaps_curve", out)
    for r in results:
        if r["extra"] == 2.0:
            print(r)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    args = p.parse_args()
    if args.source:
        reduce(args.source, args.out or INPUT, args.download)
    else:
        prediction(args.folder, args.out or OUT)
