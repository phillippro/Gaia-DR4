from known import *
import numpy as np
from scipy.spatial import cKDTree

q = "select pl_name,hostname,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,pl_orbper,pl_bmassj,pl_bmassprov,st_mass,st_masserr1,st_masserr2,disc_year from pscomppars"


def vec(ra, de):
    a, b = np.radians(ra), np.radians(de)
    return np.c_[np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)]


def run():
    p = pd.read_csv("../parent.csv")
    xyz = vec(
        p.ra - 2.0 * p.pmra / (3.6e6 * np.cos(np.radians(p.dec))), p.dec - 2.0 * p.pmdec / 3.6e6
    )
    print(np.isfinite(xyz).all())
    tree = cKDTree(xyz)
    for columns in [q, q.replace("gaia_dr3_id,", "")]:
        try:
            r = requests.get(url, params={"query": columns, "format": "csv"}, timeout=60)
            print(r.status_code, r.text[:250])
            r.raise_for_status()
            s = pd.read_csv(io.BytesIO(r.content))
            d = s.dropna(subset=["ra", "dec"]).copy()
            h = d.hip_name.str.extract("(\\d+)")[0].astype("Int64")
            dist, ix = tree.query(vec(d.ra, d.dec))
            d["sep2_as"] = dist * 206264.806
            d["source_id"] = p.source_id.to_numpy()[ix]
            d["hip"] = p.hip.to_numpy()[ix]
            d["hip_ok"] = h.eq(d.hip).fillna(False)
            if "gaia_dr3_id" in d:
                d["id_ok"] = d.gaia_dr3_id.str.extract("(\\d{9,})")[0].eq(d.source_id.astype(str))
            match = d[d.sep2_as < 2]
            print(len(s), len(match), match.source_id.nunique())
            print(match[~match.hip_ok][["pl_name", "hip", "hip_name", "sep2_as"]].head(50))
            match.to_csv("known_positional.csv", index=False)
            Path("known_positional.json").write_text(
                json.dumps(
                    dict(
                        q=columns,
                        url=url,
                        n=len(s),
                        m=len(match),
                        sha256=hashlib.sha256(r.content).hexdigest(),
                    )
                )
            )
            return
        except Exception as e:
            print(str(e)[:400])
    raise RuntimeError("NASA archive query failed")


if __name__ == "__main__":
    run()
