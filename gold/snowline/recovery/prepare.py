"""Replay the frozen GJCC 0.6 draws and extract the Snowline trial subset."""
import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REVISION = "ff090391eabf1ef3dbb642987c9c87f07258c407"
MANIFEST = "c3dae1d6852f0b3e1794d1fb5813e33a8bd5d57ca4cd52978b023e34ed47c17f"
LAYOUT = "d6039af9203a3589375e02c5cb54f5d49914dd697fdd568ed939e48b2483fc54"
P_EDGES = np.array([10., 100., 365.25, 1000., 2000., 4000.])
M_EDGES = np.array([1., 13., 80., 200., 500., 1000.])


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(path, digest):
    require(sha256(path.read_bytes()).hexdigest() == digest, f"Checksum mismatch: {path}")


def draws(host):
    """Match science/inject.py make() through the eccentricity draw, before cuts."""
    cells = np.array(host.cells.split(), dtype=int)
    require(len(cells) == host.n_geom and ((cells >= 0) & (cells < 25)).all(), "Bad cells")
    p, m = np.divmod(cells, 5)
    rng = np.random.default_rng(np.random.SeedSequence([619122026, host.source_id]))
    period = np.exp(rng.uniform(np.log(P_EDGES[p]), np.log(P_EDGES[p+1])))
    mass = np.exp(rng.uniform(np.log(M_EDGES[m]), np.log(M_EDGES[m+1])))
    eccentricity = rng.uniform(0, .9, len(cells))
    return p, m, period, mass, eccentricity


def extract(v06, mass_min=5., mass_max=20.):
    require(M_EDGES[0] <= mass_min < mass_max <= M_EDGES[-1],
            "Requested masses must lie in the injection domain")
    manifest = v06 / "counts/manifest.json"
    layout_path = v06 / "external/layout.csv.gz"
    verify(manifest, MANIFEST)
    verify(layout_path, LAYOUT)
    hashes = json.loads(manifest.read_text())["files"]
    layout = pd.read_csv(layout_path, dtype={"source_id": "int64", "region": str})
    require(layout.source_id.is_unique and len(layout) == 6221, "Unexpected host list")
    require(set(layout.region + ".parquet") == set(hashes), "Missing sky region")
    selected = []
    totals = np.zeros(5, dtype=int)
    for name, digest in sorted(hashes.items()):
        path = manifest.parent / name
        verify(path, digest)
        hosts = layout[layout.region == path.stem].sort_values("source_id")
        cols = ["source_id", "trial", "positive", "noise", "p_bin", "m_bin", "e_bin",
                "g_bin", "oo", "oo_hit"]
        trials = pd.read_parquet(path, columns=cols).sort_values(["source_id", "trial"])
        require(len(trials) == 4 * hosts.n_geom.sum(), f"Trial count changed in {name}")
        det = trials.oo.eq(1)
        totals += [len(trials), trials.positive.sum(), (det & ~trials.positive).sum(),
                   (det & trials.positive).sum(), (det & trials.positive & trials.oo_hit.gt(0)).sum()]

        # Each host has four contiguous blocks with the same ordering of geometries.
        # Validate every key and bin before retaining any draws from this region.
        col = {k: trials[k].to_numpy() for k in cols}
        start = 0
        for h in hosts.itertuples(index=False):
            n = h.n_geom
            sl = slice(start, start + 4*n)
            start += 4*n
            p, m, days, mj, ecc = draws(h)
            expected = dict(source_id=h.source_id, trial=np.arange(4*n), g_bin=h.g_bin,
                            positive=np.arange(4*n) >= 2*n,
                            noise=np.repeat(["synthetic", "empirical"] * 2, n),
                            p_bin=np.tile(p, 4), m_bin=np.tile(m, 4),
                            e_bin=np.tile(np.searchsorted([.3, .6, .8], ecc, side="right"), 4))
            for key, values in expected.items():
                require(np.all(col[key][sl] == values), f"Replay mismatch for {h.source_id} {key}")
            if not (.6 <= h.m1_msun <= 1.4 and 0 < h.distance_pc <= 500):
                continue
            keep = np.flatnonzero((mj >= mass_min) & (mj < mass_max))
            flags = col["oo"][sl].reshape(4, n)
            hits = col["oo_hit"][sl].reshape(4, n)
            for j in keep:
                selected.append((h.source_id, h.region, h.m1_msun, h.distance_pc, n, j,
                                 days[j], mj[j], ecc[j], *flags[:, j], *hits[2:, j]))
    require(totals.tolist() == [2000000, 1000000, 211, 237868, 205550],
            f"Native OpenOrbit reference counts changed: {totals}")
    return pd.DataFrame(selected, columns=(
        "source_id region host_msun distance_pc n_geom j days mass_mj e "
        "synthetic_control empirical_control synthetic_det empirical_det "
        "synthetic_hit empirical_hit").split())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v06", type=Path, default=HERE.parents[2] / "gjcc-multipeak/v06")
    parser.add_argument("--out", type=Path, required=True, help="New .csv.gz file")
    parser.add_argument("--mass-min", type=float, default=5., help="Inclusive lower limit in Jupiter masses")
    parser.add_argument("--mass-max", type=float, default=20., help="Exclusive upper limit in Jupiter masses")
    args = parser.parse_args()
    sample = extract(args.v06, args.mass_min, args.mass_max)
    raw = sample.to_csv(index=False, float_format="%.15g").encode()
    with args.out.open("xb") as stream:
        stream.write(gzip.compress(raw, mtime=0))
    print(len(sample), "geometries on", sample.source_id.nunique(), "hosts")
    print("Uncompressed SHA-256", sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
