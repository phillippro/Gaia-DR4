"""Gaia @ AIP data-delivery fallback. Start a small fixed list of TAP jobs, then poll without duplicate submissions."""

import argparse
import time
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd
import requests

TAP = "https://gaia.aip.de/tap/async"
UWS = "https://gaia.aip.de/uws/data-delivery"


def submit(s, endpoint, params):
    response = s.post(endpoint, data=params, timeout=90)
    response.raise_for_status()
    if ET.fromstring(response.content).findtext("{*}jobId") is None:
        raise ValueError("AIP did not issue a job identifier")
    return response.url.rstrip("/")


def run(s, path):
    state = path.read_text() if path.exists() else ""
    if not state:
        raise ValueError("job URL required")
    phase = s.get(state + "/phase", timeout=50)
    phase.raise_for_status()
    if phase.text.strip() == "PENDING":
        s.post(state + "/phase", data={"PHASE": "RUN"}, timeout=60).raise_for_status()
        return "QUEUED"
    if phase.text.strip() in ["ABORTED", "ERROR"]:
        raise RuntimeError(s.get(state + "/error", timeout=25).text[:450])
    return phase.text.strip()


def process(root, name, ids):
    tap = root / (name + ".tap")
    job = root / (name + ".job")
    result = root / (name + ".vot")
    if result.exists():
        return
    s = requests.Session()
    if not tap.exists():
        if not all(j.isdigit() for j in ids) or len(ids) > 1000:
            raise ValueError("Expected up to 1,000 DR4 IDs")
        query = (
            "SELECT source_id FROM gaiadr4.all_source_flags WHERE source_id IN ("
            + ",".join(ids)
            + ")"
        )
        tap.write_text(
            submit(
                s,
                TAP,
                {"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": query, "FORMAT": "csv"},
            )
        )
    if not job.exists():
        phase = run(s, tap)
        print(name, "TAP", phase, flush=True)
        if phase != "COMPLETED":
            return
        job.write_text(
            submit(
                s,
                UWS,
                {
                    "job_id": tap.read_text().rsplit("/", 1)[1],
                    "table_name": "epoch_photometry_ccd",
                },
            )
        )
    phase = run(s, job)
    print(name, "delivery", phase, flush=True)
    if phase == "COMPLETED":
        response = s.get(job.read_text() + "/results/votable", timeout=160)
        response.raise_for_status()
        result.write_bytes(response.content)
        print(name, result, len(response.content), flush=True)


def main(path, root):
    import concurrent.futures as cp
    import hashlib

    root.mkdir(exist_ok=True, parents=True)
    x = pd.read_csv(path, dtype={"source_id": str})
    ids = sorted(x.source_id.unique())
    groups = {}
    for i in range(0, len(ids), 600):
        gr = ids[i : i + 600]
        groups[hashlib.sha256(",".join(gr).encode()).hexdigest()[:16]] = gr
    with cp.ThreadPoolExecutor(2) as pool:
        for i in range(28):
            work = [
                pool.submit(process, root, name, group)
                for name, group in groups.items()
                if not (root / (name + ".vot")).exists()
            ]
            if not work:
                return
            for future in work:
                future.result()
            time.sleep(4 if i < 2 else 10)
    if any(not (root / (name + ".vot")).exists() for name in groups):
        raise TimeoutError(
            "AIP is still processing. Resume with the same command and directory."
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path)
    p.add_argument("--root", type=Path, default=Path("aip"))
    a = p.parse_args()
    main(a.input, a.root)
