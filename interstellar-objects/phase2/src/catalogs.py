"""Query fixed-position catalogues and check for overlapping ground exposures."""

from common import *
from concurrent.futures import ThreadPoolExecutor
import requests, io, time, re

A = O / "catalogs"
A.mkdir(exist_ok=True)


def fetch(job):
    s, cat, url, params = job
    p = A / f"{s.tid}_{cat}.txt"
    req = requests.Request("GET", url, params=params).prepare().url
    rec = dict(source=s.source_id, tid=s.tid, catalog=cat, url=req)
    for pause in (0, 2, 5):
        try:
            if not p.exists():
                time.sleep(pause)
                r = requests.get(url, params=params, timeout=50)
                r.raise_for_status()
                if (
                    ("<!doctype" in r.text.lower())
                    or ("<html" in r.text.lower())
                    or ("ERROR" in r.text[:400])
                ):
                    raise ValueError(r.text[:100])
                p.write_bytes(r.content)
            t = p.read_text()
            if cat == "DR3":
                rows = [v for v in t.splitlines() if v and not v.startswith("#")]
                if len(rows) < 4:
                    return dict(rec, status="ok", count=0)
                a = pd.read_csv(
                    io.StringIO("\n".join([rows[0]] + rows[3:])), sep="\t", dtype=str
                )
                a.columns = a.columns.str.strip()
                dt = Time(s.tutc + jd0, format="jd", scale="utc").jyear - 2016
                ra = a.RA_ICRS.astype(float)
                de = a.DE_ICRS.astype(float)
                x = ra + pd.to_numeric(a.pmRA, errors="coerce").fillna(
                    0
                ) * dt / 3.6e6 / np.cos(np.radians(de))
                y = de + pd.to_numeric(a.pmDE, errors="coerce").fillna(0) * dt / 3.6e6
                key, mag, nn = "Source", "Gmag", "Ng"
            elif cat == "ZTF":
                return dict(
                    rec,
                    status="ok",
                    count=int(re.search(r"RowsRetrieved\s*=\s*(\d+)", t)[1]),
                )
            else:
                if not t.strip():
                    return dict(rec, status="ok", count=0)
                a = pd.read_csv(p, dtype=str)
                if not len(a):
                    return dict(rec, status="ok", count=0)
                if cat == "PS1":
                    x, y = a.raMean, a.decMean
                    key, mag, nn = "objID", "rMeanPSFMag", "nDetections"
                else:
                    x, y = a.ra_img, a.decl_img
                    key, mag, nn = "object_id", "mag_psf", "image_id"
            d = near(
                x.astype(float).to_numpy(), y.astype(float).to_numpy(), s.ra, s.dec
            )
            j = d.argmin()
            return dict(
                rec,
                status="ok",
                count=len(a),
                sep=d[j],
                objid=str(a[key].iloc[j]).strip(),
                mag=str(a[mag].iloc[j]).strip(),
                n_close=int((d < 0.5).sum()),
                visits=str(a[nn].iloc[j]).strip() if nn in a and cat != "SM" else "",
            )
        except Exception as e:
            msg = str(e)[:130]
    return dict(rec, status=msg, count=-1)


if __name__ == "__main__":
    jobs = []
    for s in sel.itertuples():
        jobs.append(
            (
                s,
                "DR3",
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                {
                    "-source": "I/355/gaiadr3",
                    "-c": f"{s.ra} {s.dec}",
                    "-c.rs": "7",
                    "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,Ng,RUWE",
                },
            )
        )
        if s.dec > -30.1:
            jobs.append(
                (
                    s,
                    "PS1",
                    "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
                    dict(ra=s.ra, dec=s.dec, radius=0.002),
                )
            )
        if s.dec < 10:
            jobs.append(
                (
                    s,
                    "SM",
                    "https://skymapper.anu.edu.au/sm-cone/public/query",
                    dict(
                        RA=s.ra,
                        DEC=s.dec,
                        SR=0.002,
                        RESPONSEFORMAT="CSV",
                        CATALOG="dr4.photometry",
                    ),
                )
            )
        if s.visit == 1:
            jobs.append(
                (
                    s,
                    "ZTF",
                    "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
                    dict(
                        POS=f"{s.ra},{s.dec}",
                        SIZE="8",
                        INTERSECT="OVERLAPS",
                        WHERE=f"obsjd>{s.tutc + jd0 - 7:.6f} AND obsjd<{s.tutc + jd0 + 7:.6f}",
                    ),
                )
            )
    with ThreadPoolExecutor(5) as pool:
        df = pd.DataFrame(list(pool.map(fetch, jobs)))
    df.to_csv(O / "catalogs.csv", index=False)
    print(df.drop(columns="url").to_string(index=False))
