from ps1 import *

if __name__ == "__main__":
    z = pd.read_csv(R / "orbits--fine.csv")
    ids = z.query("n_sm==2 and chi2<3*dof and dchi_bound>9").source_id
    b = pd.read_csv(D / "linked.csv")
    b = b[b.source_id.isin(ids) & (b.dec > -30.2)]
    with cf.ThreadPoolExecutor(4) as pool:
        f = pd.DataFrame(
            pool.map(query, b.itertuples()),
            columns="source_id transit_id sm_ra sm_dec approx_G nPS1 sep objID nDetections raMean decMean r i".split(),
        )
    f.to_csv(R / "ps1_double.csv", index=False)
    print(f.groupby("source_id").sep.agg(["size", "min", "max"]))
