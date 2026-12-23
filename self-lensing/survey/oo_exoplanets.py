"""Angular check against NASA Exoplanet Archive. No proper-motion propagation."""

import sys
from io import BytesIO
from pathlib import Path

import astropy.coordinates as coord
import pandas as pd
import requests


def collect(filename):
    source = pd.read_csv(filename, dtype={"source_id": str})
    coords = coord.SkyCoord(source.ra, source.dec, unit="deg")
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    queries = {
        "toi": "SELECT tid,toi,ra,dec,tfopwg_disp,pl_orbper FROM toi",
        "pscomppars": "SELECT hostname,gaia_dr3_id,ra,dec,pl_orbper FROM pscomppars",
    }
    rows = []
    for name, query in queries.items():
        result = requests.get(url, params={"query": query, "format": "csv"}, timeout=90)
        result.raise_for_status()
        catalog = pd.read_csv(BytesIO(result.content), dtype={"toi": str}).dropna(
            subset=["ra", "dec"]
        )
        indices, separation, _ = coords.match_to_catalog_sky(
            coord.SkyCoord(catalog.ra, catalog.dec, unit="deg")
        )
        use = separation.arcsec < 5
        print(name, len(catalog), int(use.sum()))
        left = source.loc[use, ["source_id", "label", "P"]].reset_index(drop=True)
        right = catalog.iloc[indices[use]].reset_index(drop=True)
        rows.append(
            pd.concat(
                [left.assign(table=name, sep_arcsec=separation.arcsec[use]), right],
                axis=1,
            )
        )
    return pd.concat(rows, ignore_index=True)


if __name__ == "__main__":
    collect(sys.argv[1]).to_csv(Path("oo_planet_checks.csv"), index=False)
