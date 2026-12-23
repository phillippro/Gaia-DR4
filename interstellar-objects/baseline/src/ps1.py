from scan import *
import requests, concurrent.futures as cf

outdir = D / "ps1"
outdir.mkdir(exist_ok=True)


def query(s):
    t = int(s.transit_id)
    p = outdir / f"{t}.csv"
    url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
    if not p.exists():
        try:
            r = requests.get(
                url, params=dict(ra=s.ra, dec=s.dec, radius=0.0015), timeout=60
            )
            if r.ok and (not r.text.strip() or "raMean" in r.text):
                p.write_bytes(r.content)
            else:
                print(t, r.status_code, r.text[:80], flush=True)
        except Exception as e:
            print(t, e, flush=True)
    ans = [int(s.source_id), t, s.ra, s.dec, s.approx_g_mag]
    if not p.exists():
        return ans + [-1]
    if p.stat().st_size < 3:
        return ans + [0]
    a = pd.read_csv(p, dtype={"objID": str})
    if not len(a):
        return ans + [0]
    v = vec(a.raMean.values, a.decMean.values)
    x = np.linalg.norm(v - vec(s.ra, s.dec), axis=1) * 206264.806
    i = np.argmin(x)
    return (
        ans
        + [len(a), x[i]]
        + a.loc[
            i,
            ["objID", "nDetections", "raMean", "decMean", "rMeanPSFMag", "iMeanPSFMag"],
        ].tolist()
    )


if __name__ == "__main__":
    z = pd.read_csv(R / "orbits--fine.csv")
    ids = z.query("n_sm>=3 and chi2<3*dof and dchi_bound>9").source_id
    b = pd.read_csv(D / "linked.csv")
    b = b[b.source_id.isin(ids) & (b.dec > -30.1)]
    with cf.ThreadPoolExecutor(6) as pool:
        f = pd.DataFrame(
            pool.map(query, b.itertuples()),
            columns="source_id transit_id sm_ra sm_dec approx_G nPS1 sep objID nDetections raMean decMean r i".split(),
        )
    f.to_csv(R / "ps1.csv", index=False)
    print(f.groupby("source_id").sep.agg(["size", "min", "max"]))
