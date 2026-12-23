"""Catalogue test of the isolated -4172920543 candidate in the second scan."""

from catalogs import *
from types import SimpleNamespace

v = pd.read_csv(R / "alternatives.csv")
x = v[(v.sid == -4172920543) & (v.visit == 1) & (v.recurrence_as > 0.5)]
res = []
for a in x.itertuples():
    s = SimpleNamespace(
        tid=a.alt_tid,
        source_id=a.sid,
        tutc=float(sel[(sel.source_id == a.sid) & (sel.visit == 2)].tutc.iloc[0]),
        ra=a.ra,
        dec=a.dec,
    )
    res.append(
        fetch(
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
    )
    res.append(
        fetch(
            (
                s,
                "PS1",
                "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
                dict(ra=s.ra, dec=s.dec, radius=0.002),
            )
        )
    )
df = pd.DataFrame(res)
print(df.to_string(index=False))
df.to_csv(O / "alt_catalogs.csv", index=False)
