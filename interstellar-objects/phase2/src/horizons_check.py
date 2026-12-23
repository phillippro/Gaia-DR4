from common import *
import requests, io, time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime

raw = O / "jpl"
raw.mkdir(exist_ok=True)


def job(w):
    name, code, site, epochs, ras, decs = w
    args = dict(
        COMMAND=code,
        CENTER=site,
        TLIST="\n".join(f"{t:.10f}" for t in epochs),
        CSV_FORMAT="YES",
        EXTRA_PREC="YES",
        CAL_FORMAT="JD",
        ANG_FORMAT="DEG",
        EPHEM_TYPE="OBSERVER",
        QUANTITIES="1,3,9,19,20,36",
    )
    p = raw / (name + ".txt")
    url = raw / (name + ".url")
    if not p.exists():
        for i in range(3):
            try:
                r = requests.get(
                    "https://ssd.jpl.nasa.gov/api/horizons.api",
                    params={
                        "format": "text",
                        **{k: "'" + v + "'" for k, v in args.items()},
                    },
                    timeout=55,
                )
                if "$$EOE" in r.text:
                    url.write_text(r.url + "\n")
                    p.write_bytes(r.content)
                    break
                print(name, r.status_code, r.text[:340])
                time.sleep(2)
            except Exception as e:
                print(str(e)[:140])
    if not p.exists():
        return []
    a = pd.read_csv(
        io.StringIO(p.read_text().split("$$SOE")[1].split("$$EOE")[0]), header=None
    )
    ds = near(a[3].values, a[4].values, ras, decs)
    return [
        [name, code, site, t, r, d, sep]
        for t, r, d, sep in zip(a[0].values, a[3].values, a[4].values, ds)
    ]


if __name__ == "__main__":
    jobs = []
    for sid, code in [
        (-4172920543, "2016 YV31"),
        (-4172920543, "2024 VH12"),
        (-4165652495, "2026 RW172"),
        (-4165652495, "155780;"),
    ]:
        v = sel[sel.source_id == sid].sort_values("epoch")
        jobs.append(
            (
                code.replace(" ", "").strip(";") + "_gaia",
                code,
                "@-139479",
                v.tutc.values + jd0,
                v.ra.values,
                v.dec.values,
            )
        )
    a = pd.read_csv(O / "UnnObs_local.csv.gz")
    v = a[a.tag.str.strip() == "K16Y31V"].drop_duplicates("t").sort_values("t")
    jobs.append(
        (
            "2016YV31_G96",
            "2016 YV31",
            "G96",
            v.t.values + jd0,
            v.ra.values,
            v.dec.values,
        )
    )
    with ThreadPoolExecutor(3) as pool:
        out = [v for g in pool.map(job, jobs) for v in g]
    z = pd.DataFrame(out, columns="name MPC center jd ra dec sep".split())
    z.to_csv(R / "jplcheck.csv", index=False)
    print(z)
