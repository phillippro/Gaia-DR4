"""Make a self-contained interactive supplement from the published fit tables."""
import json
from pathlib import Path
import numpy as np
from gaia_fit import physical_rows
from observations import read, b

ROOT = Path(__file__).resolve().parent


def payload():
    data = read("gaia_fit.tsv")
    sky = read("gaia_joint.tsv")
    if len(data) != 42 or [r["transit_id"] for r in data] != [r["transit_id"] for r in sky]:
        raise ValueError("unaligned AL and sky profiles")
    aliases = read("circular_fit.tsv")
    ref = read("transits.tsv")
    for table in (aliases, ref):
        if [r["transit_id"] for r in data] != [r["transit_id"] for r in table]:
            raise ValueError("inconsistent trial sample")
    period = float(read("circular_summary.tsv")[0]["catalogue_period"])
    rows = []
    for a, c, u, v in zip(data, sky, aliases, ref):
        row = {k: (v if k == "transit_id" else float(v)) for k, v in {**a, **c}.items()}
        row.update({k: float(u[k]) for k in u if k.endswith(("_residual", "_signal"))})
        row.update(t=float(v["t"]), parallax_factor=float(v["p"]), catalogue_period=period)
        rows.append(row)
    curves = {}
    for p, rec in physical_rows().items():
        x = np.array([float(rec[k]) for k in b.PARAMS])
        t = b.REF_A + np.linspace(0, p, 601)
        curves[p] = (25.17 * b.reflex(t, x[6:])).T.round(7).tolist()
    return dict(rows=rows, curves=curves, period=period)


def run():
    template = (ROOT / "viewer.html.in").read_text()
    if template.count("{{AL_TABLE}}") != 1:
        raise ValueError("missing data slot")
    html = template.replace(
        "{{AL_TABLE}}", json.dumps(payload(), separators=(",", ":"), allow_nan=False)
    )
    out = ROOT / "output" / "HD41004_Gaia_DR4.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(out.name, out.stat().st_size, "bytes")


if __name__ == "__main__":
    run()
