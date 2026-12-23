"""Obtain public visit metadata from SDSS DR17 and NEID L2."""

from pathlib import Path

import requests

root = Path(__file__).resolve().parent / "63082902"
neid = "https://neid.ipac.caltech.edu/TAP/sync"
sdss = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
q = "select l2filename,l2procversion,object,obsdate,obsjd,exptime,ccfjdsum,ccfrvsum,ccfrvmod,dvrms,ccfnoise,qrad,qdecd,tcsrad,tcsdecd,rejected,flagged from neidl2 where (qrad between 117.97 and 118.01 and qdecd between 18.10 and 18.15) or (tcsrad between 117.97 and 118.01 and tcsdecd between 18.10 and 18.15)"
a = "select * from apogeeVisit where apogee_id='2M07515777+1807352'"
for path, u, sql in [("neid", neid, {"query": q}), ("apogee", sdss, {"cmd": a})]:
    csv = root / (path + ".csv")
    if csv.exists():
        continue
    r = requests.get(u, params=dict(sql, format="csv"), timeout=90)
    print(path, r.status_code, len(r.content), r.text[:400], flush=True)
    r.raise_for_status()
    csv.write_bytes(r.content)
