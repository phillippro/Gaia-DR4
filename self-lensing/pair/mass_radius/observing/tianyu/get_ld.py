"""Capture a local optical limb-darkening comparison from VizieR."""

from pathlib import Path
import requests
from io import StringIO
import pandas as pd

url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
q = {
    "-source": "J/A+A/529/A75/table-af",
    "Teff": "4250",
    "logg": "4.5",
    "Z": "0.0",
    "xi": "2",
    "-out.max": "2000",
}
r = requests.get(url, params=q, timeout=45)
r.raise_for_status()
df = pd.read_csv(StringIO(r.text), sep="\t", comment="#", dtype=str)
df = df.iloc[2:].apply(lambda x: x.str.strip())
df = df[["Teff", "logg", "Z", "xi", "a", "b", "Filt", "Met", "Mod"]]
sel = df.query("Filt=='Kp' and Met=='L' and Mod=='A'")
assert len(sel) == 1
print(sel.to_string(index=False))
assert float(sel.a.iloc[0]) == 0.6834 and float(sel.b.iloc[0]) == 0.0718
raw = Path(__file__).resolve().parent / "raw"
raw.mkdir(exist_ok=True)
sel.to_csv(raw / "kepler.csv", index=False)
