import requests, concurrent.futures as cf, zipfile, io, pathlib

ids = {27: "4477619404565816448", 4: "6081751760764752640", 32: "4072369144058313216"}


def fetch(pair):
    j, typ = pair
    f = pathlib.Path(str(j) + typ + ".csv")
    if f.exists():
        return
    r = requests.get(
        "https://gea.esac.esa.int/data-server/data",
        params=dict(
            ID=ids[j],
            RELEASE="Gaia DR4",
            RETRIEVAL_TYPE=typ,
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
        ),
        timeout=240,
    )
    b = r.content
    if b.startswith(b"PK"):
        z = zipfile.ZipFile(io.BytesIO(b))
        print(z.namelist()[:2])
        b = z.read(z.namelist()[0])
    print(j, typ, r.status_code, len(b), b[:145], flush=True)
    r.raise_for_status()
    assert b"source_id" in b[:100] and ids[j].encode() in b[:2500]
    f.write_bytes(b)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(6) as pool:
        list(
            pool.map(
                fetch,
                [
                    (j, t)
                    for j in ids
                    for t in [
                        "EPOCH_ASTROMETRY",
                        "EPOCH_PARAMETERS_RVS_SINGLE",
                        "EPOCH_SPECTRUM_RVS",
                    ]
                ],
            )
        )
    from query import ask

    if not pathlib.Path("sources.csv").exists():
        ask("SELECT * FROM gaiadr4.gaia_source WHERE source_id IN @", "sources")
