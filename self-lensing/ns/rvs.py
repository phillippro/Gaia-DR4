"""Retrieve the velocity table with asynchronous TAP, preserving 64-bit IDs."""

from epochs import *
from xml.etree import ElementTree as ET
import io


def fetch_rv():
    work = Path("cache")
    work.mkdir(exist_ok=True)
    tap = work / "velocity.tap"
    s = requests.Session()
    ids = pd.read_csv(out / "systems.csv", dtype=str).source_id.to_list()
    if not tap.exists():
        cols = "source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2"
        q = (
            "SELECT "
            + cols
            + " FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ("
            + ",".join(ids)
            + ")"
        )
        tap.write_text(
            submit(
                s,
                TAP,
                dict(
                    REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=500000, QUERY=q
                ),
            )
        )
    for i in range(36):
        phase = run(s, tap)
        if phase == "COMPLETED":
            url = tap.read_text().strip()
            meta = ET.fromstring(s.get(url, timeout=90).content)
            n = int(meta.find(".//{*}parameter[@id='nrows']").text)
            r = s.get(url + "/results/parquet", timeout=250)
            r.raise_for_status()
            d = pd.read_parquet(io.BytesIO(r.content))
            assert (
                len(d) == n and n < 500000 and d.source_id.astype(str).isin(ids).all()
            )
            d.to_csv(work / "rv_parsed.csv", index=False)
            return
        time.sleep(10)
    raise TimeoutError("Re-run to resume")


if __name__ == "__main__":
    fetch_rv()
