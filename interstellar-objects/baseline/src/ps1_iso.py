from ps1 import *

if __name__ == "__main__":
    z = pd.read_csv(R / "nearest_af.csv")
    z = z[(z.sep < 5) | (z.wid == 6)].sort_values("sep").head(5)
    z = z.rename(
        columns={
            "ra_low_precision": "ra",
            "dec_low_precision": "dec",
            "approx_g": "approx_g_mag",
            "wid": "source_id",
        }
    )
    with cf.ThreadPoolExecutor(3) as pool:
        f = pd.DataFrame(
            pool.map(query, z.itertuples()),
            columns="window transit_id af_ra af_dec approx_G nPS1 sep objID nDetections raMean decMean r i".split(),
        )
    f.to_csv(R / "ps1_iso.csv", index=False)
    print(f.to_string(index=False))
