"""Public cone checks for magnitudes. Keep the survey passbands separate."""

import requests
import io
import pandas as pd
from pathlib import Path

D = Path(__file__).resolve().parent
if __name__ == "__main__":
    tables = []
    for cat in ["B/denis/denis", "IV/38/tic", "I/322A/out", "I/355/gaiadr3"]:
        try:
            url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
            params = {
                "-source": cat,
                "-c": "102.073642 -33.017858",
                "-c.rs": "4",
                "-out.add": "_r",
                "-out.all": "1",
                "-sort": "_r",
                "-out.max": "10",
            }
            r = requests.get(url, params=params, timeout=22)
            r.raise_for_status()
            z = pd.read_csv(
                io.StringIO(r.content.decode("utf-8")), sep="\t", comment="#", dtype=str
            )
            z = z.iloc[2:].reset_index(drop=True)
            cols = [
                i
                for i in z
                if i.lower()
                in [
                    "_r",
                    "raj2000",
                    "dej2000",
                    "imag",
                    "i_mag",
                    "icmag",
                    "ic",
                    "tmag",
                    "e_tmag",
                    "e_imag",
                    "e_icmag",
                    "rp_mag",
                    "rpmag",
                    "bpmag",
                    "gmag",
                    "vmag",
                    "tic",
                    "denis",
                    "source",
                    "i.cous",
                    "imagflg",
                    "f_imag",
                    "q_i",
                    "ra_icrs",
                    "de_icrs",
                ]
            ]
            print(cat, cols, z[cols].to_string(index=False), flush=True)
            if len(z):
                b = z[cols].copy()
                b["catalog"] = cat
                b["query"] = r.url
                tables.append(b)
        except Exception as e:
            print(cat, str(e), flush=True)
    if tables:
        pd.concat(tables).to_csv(D / "magnitudes.csv", index=False)
