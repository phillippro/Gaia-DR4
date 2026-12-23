from stars import *

url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"


def run():
    h = pd.read_csv("../parent.csv")
    for fields in [
        "pl_name,hostname,hip_name,ra,dec,sy_pmra,sy_pmdec,pl_orbper,pl_bmassj,pl_bmassprov,st_mass,st_masserr1,st_masserr2,disc_year",
        "pl_name,hostname,hip_name,ra,dec,pl_orbper,pl_bmassj,pl_bmassprov,st_mass",
    ]:
        try:
            q = f"select {fields} from pscomppars where hip_name is not null"
            r = requests.get(url, params={"query": q, "format": "csv"}, timeout=80)
            print(r.status_code, r.text[:350])
            r.raise_for_status()
            d = pd.read_csv(io.BytesIO(r.content))
            d["hip"] = d.hip_name.str.extract("(\\d+)").astype(int)
            j = d.merge(h[["hip", "source_id"]], on="hip", how="inner")
            print(len(d), len(j), j.source_id.nunique())
            j.to_csv("known.csv", index=False)
            Path("known.json").write_text(
                json.dumps(
                    dict(
                        url=url,
                        q=q,
                        sha256=hashlib.sha256(r.content).hexdigest(),
                        n=len(d),
                        matched=len(j),
                    )
                )
            )
            return
        except Exception as e:
            print(str(e)[:350])
    raise RuntimeError("NASA archive query failed")


if __name__ == "__main__":
    run()
