import pandas as pd, requests, concurrent.futures as cf, os

x = pd.read_csv("eso.csv").query('instrument_name=="ESPRESSO"').sort_values("t_min")
os.makedirs("eso", exist_ok=True)
x = x[x.obs_release_date < "2026-12-30"]


def run(i):
    f = "eso/" + i + ".fits"
    if os.path.isfile(f):
        return
    for u in [
        "https://dataportal.eso.org/dataPortal/file/",
        "https://archive.eso.org/dataset/",
    ]:
        try:
            r = requests.get(u + i, timeout=120)
            print(i, r.status_code, len(r.content), r.content[:45], flush=True)
            if r.content.startswith(b"SIMPLE"):
                open(f, "wb").write(r.content)
                return
        except Exception as e:
            print(str(e)[:90])


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(6) as pool:
        list(pool.map(run, x.dp_id))
