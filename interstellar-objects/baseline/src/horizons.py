from pathlib import Path
import requests, concurrent.futures

root = Path(__file__).resolve().parents[1]


def request(name, target, center, start, end, step, obs=True):
    p = root / "data" / (name + ".txt")
    if p.exists():
        return
    opts = dict(
        COMMAND=target,
        CENTER=center,
        START_TIME=start,
        STOP_TIME=end,
        STEP_SIZE=step,
        CSV_FORMAT="YES",
        EXTRA_PREC="YES",
        CAL_FORMAT="JD",
        ANG_FORMAT="DEG",
        EPHEM_TYPE="OBSERVER" if obs else "VECTORS",
    )
    if obs:
        opts.update(QUANTITIES="1,3,9,19,20,23,24,36")
    else:
        opts.update(OUT_UNITS="AU-D", VEC_TABLE="2", REF_PLANE="FRAME", VEC_CORR="NONE")
    try:
        r = requests.get(
            "https://ssd.jpl.nasa.gov/api/horizons.api",
            params={"format": "text", **{k: "'" + v + "'" for k, v in opts.items()}},
            timeout=155,
        )
        (root / "queries" / (name + ".url")).write_text(r.url + "\n")
        print(name, r.status_code, len(r.content), r.text[:220], flush=True)
        if "$$EOE" in r.text:
            p.write_bytes(r.content)
        else:
            print(r.text[-580:], flush=True)
    except Exception as ex:
        print(ex, flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as e:
        for i, start, end, step in [
            ("1I", "2017-06-01", "2018-03-01", "30m"),
            ("2I", "2018-10-01", "2020-01-21", "1h"),
        ]:
            e.submit(request, i, i, "@-139479", start, end, step)
        e.submit(
            request,
            "gaia_sun",
            "-139479",
            "@10",
            "2016-11-01",
            "2020-01-22",
            "6h",
            False,
        )
        e.submit(
            request, "earth_sun", "399", "@10", "2016-11-01", "2020-01-24", "3h", False
        )
