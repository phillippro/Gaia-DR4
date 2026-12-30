"""Check DR4-dev GAMS compact object release subset against phillippro/Gaia-DR4."""

from pathlib import Path
import subprocess
import pandas as pd


def download(name, query, endpoint="https://tap.gams-triage.org/tap/sync"):

    csvfile = Path(name + ".csv")
    tmp = csvfile.with_suffix(".tmp")
    subprocess.run(
        [
            "curl",
            "-fSLs",
            "-G",
            endpoint,
            "-o",
            str(tmp),
            "--max-time",
            "150",
            "--retry",
            "4",
            "--retry-delay",
            "4",
            *[
                k
                for p in [
                    "REQUEST=doQuery",
                    "LANG=ADQL",
                    "FORMAT=csv",
                    "MAXREC=1000000",
                    "QUERY=" + query,
                ]
                for k in ["--data-urlencode", p]
            ],
        ],
        check=True,
    )
    if tmp.read_bytes().lstrip().startswith(b"<"):
        raise ValueError(tmp.read_text()[:300])
    tmp.replace(csvfile)
    Path(name + ".adql").write_text(query + "\n")
    return pd.read_csv(csvfile, dtype={"source_id": str})


if __name__ == "__main__":
    where = " FROM gams_dr4.catalog_default WHERE p_tr < 0.01"
    jobs = [
        ("triage", "SELECT *" + where),
        ("counts", "SELECT count(*)" + where),
        ("masses", "SELECT count(*)" + where + " AND m1*q_min BETWEEN 1.2 AND 2.5"),
        (
            "bh",
            "SELECT source_id,confidence_level FROM gaiadr4.bh_two_body_orbit",
            "https://gea.esac.esa.int/tap-server/tap/sync",
        ),
    ]
    for job in jobs:
        print(job[0], download(*job).shape, flush=True)
