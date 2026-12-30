"""Replay the AIP data delivery with the existing survey UWS client. Private job URLs remain in cache."""

import sys, time, requests
from pathlib import Path
import pandas as pd
from search_ns import out, base
from aip_ccd import run, submit, UWS, TAP
from hashlib import sha256


def fetch(work, ids, products):
    work.mkdir(exist_ok=True, parents=True)
    assert 0 < len(ids) <= 1000 and all(i.isdigit() for i in ids)
    tap = work / (sha256(",".join(ids).encode()).hexdigest()[:16] + ".tap")
    s = requests.Session()
    if not tap.exists():
        q = (
            "SELECT source_id FROM gaiadr4.all_source_flags WHERE source_id IN ("
            + ",".join(ids)
            + ")"
        )
        tap.write_text(
            submit(s, TAP, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        )
    for product in products:
        job = tap.with_suffix("." + product)
        f = work / (product + ".vot")
        if f.exists():
            continue
        for _ in range(60):
            if not job.exists():
                if run(s, tap) != "COMPLETED":
                    time.sleep(8)
                    continue
                job.write_text(
                    submit(
                        s,
                        UWS,
                        {
                            "job_id": tap.read_text().rsplit("/", 1)[1],
                            "table_name": product,
                        },
                    )
                )
            phase = run(s, job)
            print(product, phase, flush=True)
            if phase == "COMPLETED":
                response = s.get(job.read_text() + "/results/votable", timeout=300)
                response.raise_for_status()
                if b"<VOTABLE" not in response.content[:300]:
                    raise ValueError("Not a VOTable")
                f.write_bytes(response.content)
                break
            time.sleep(10)
        else:
            raise TimeoutError("Rerun without moving cache to resume.")


if __name__ == "__main__":
    d = pd.read_csv(out / "systems.csv", dtype={"source_id": str})
    extra = "--extra" in sys.argv
    ids = sorted(d.loc[d.active != extra, "source_id"])
    fetch(
        Path("additional" if extra else "cache"),
        ids,
        ["epoch_photometry", "epoch_astrometry"],
    )
