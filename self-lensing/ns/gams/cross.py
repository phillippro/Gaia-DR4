"""Cross-check additional SB1, SB2 and eclipsing solutions in Gaia DR4.
Uses anonymous ESA TAP GET queries with CSV source_id preserved as strings.
"""

from pathlib import Path
import argparse
import pandas as pd
from fetch import download

BASE = "https://gea.esac.esa.int/tap-server/tap/sync"
names = "source_id,solution_type,bit_index,period,period_error,eccentricity,eccentricity_error,arg_periastron,arg_periastron_error,t_periastron,t_periastron_error,semi_amplitude_primary,semi_amplitude_primary_error,center_of_mass_velocity,significance,gof"
queries = {
    "main": f"SELECT {names} FROM gaiadr4.nss_two_body_orbit",
    "supp": f"SELECT {names} FROM gaiadr4.nss_two_body_orbit_supp",
    "eb": "SELECT * FROM gaiadr4.vari_eclipsing_binary",
}


def cross(ids, name, q, offline):
    fn = f"cache/{name}_{ids[0]}_{len(ids)}"
    query = q + " WHERE source_id IN (" + ",".join(ids) + ")"
    if Path(fn + ".csv").exists() and Path(fn + ".adql").read_text().strip() == query:
        result = pd.read_csv(fn + ".csv", dtype={"source_id": str})
    elif offline:
        raise FileNotFoundError(fn)
    elif name == "supp" and len(ids) > 100:
        result = pd.concat(
            [cross(ids[k : k + 100], name, q, False) for k in range(0, len(ids), 100)],
            ignore_index=True,
        )
        Path(fn + ".adql").write_text(query + "\n")
        result.to_csv(fn + ".csv", index=False)
    else:
        result = download(fn, query, BASE)
    assert result.source_id.isin(ids).all(), fn
    return result


def run(path, offline):
    ids = set()
    for stem in ("nss", "oo", "secondary"):
        d = pd.read_csv(Path(path) / (stem + ".csv"), dtype={"source_id": str})
        ids.update(d[d.m2.between(1.2, 2.5)].source_id)
    ids = sorted(ids)
    print(len(ids), "unique sources", flush=True)
    Path("cache").mkdir(exist_ok=True)
    for name, q in queries.items():
        batches = [
            cross(ids[i : i + 200], name, q, offline) for i in range(0, len(ids), 200)
        ]
        nonempty = [x for x in batches if not x.empty]
        df = pd.concat(nonempty, ignore_index=True) if nonempty else batches[0]
        print(name, len(df), df.source_id.nunique(), flush=True)
        if name != "eb":
            print(df.solution_type.value_counts(), flush=True)
        df.to_csv("esa_" + name + ".csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", default="../../survey/inputs")
    p.add_argument("--offline", action="store_true")
    opts = p.parse_args()
    run(opts.inputs, opts.offline)
