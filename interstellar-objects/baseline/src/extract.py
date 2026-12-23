from cdn import *
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, pandas as pd

d = base / "data"


def extract(t):
    p = get(t)
    j = int(p.stem.split("_")[1])
    sel = pa.array(src.loc[src.bin == j, "source_id"].tolist())
    f = pq.ParquetFile(p)
    idx = pc.indices_nonzero(
        pc.is_in(f.read(columns=["source_id"])["source_id"], value_set=sel)
    )
    if len(idx) == 0:
        return
    tab = f.read(use_threads=False).take(idx)
    pq.write_table(tab, d / f"ccd_{j:02}.parquet", compression="zstd")
    print("bin", j, len(idx), flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(4) as e:
        tables = [
            pq.ParquetFile(p)
            .read(
                columns=[
                    "source_id",
                    "type",
                    "denomination",
                    "n_observations",
                    "n_photometry_transits",
                ]
            )
            .to_pandas()
            .assign(bin=i)
            for i, p in enumerate(e.map(get, urls("s")))
        ]
        allsrc = pd.concat(tables, ignore_index=True)
        src = allsrc.query("type==5").copy()
        assert len(src) == 1957
        src.to_csv(d / "unidentified.csv", index=False)
        allsrc.query("type==4").to_csv(d / "comets.csv", index=False)
        print(
            allsrc.groupby("type").source_id.agg(["size", "min", "max"]),
            src.n_observations.sum(),
            flush=True,
        )
        print(
            allsrc[
                allsrc.denomination.str.contains(
                    "Borisov|2019.Q4|2017.U1|^1I|^2I|umua", case=False, na=False
                )
            ],
            flush=True,
        )
        # The Gaia release sorts SSO entries by ID in each of 20 bins. Verify counts below.
        list(e.map(extract, [t for t in urls("o") if "_004." in t[0]]))
    obs = pa.concat_tables(
        [pq.ParquetFile(d / f"ccd_{j:02}.parquet").read() for j in range(20)]
    )
    ids = obs["source_id"].to_pandas().value_counts()
    assert (src.source_id.map(ids) == src.n_observations).all()
    pq.write_table(obs, d / "ccd.parquet", compression="zstd")
    for j in range(20):
        (d / f"ccd_{j:02}.parquet").unlink()
