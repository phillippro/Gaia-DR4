from cdn import *
import time, os, gzip, hashlib

domain = "https://data.minorplanetcenter.net/iau/"


def fetch(name, path):
    u = domain + path
    p = Path("cache") / (name + ".txt.gz")
    if p.exists():
        try:
            with gzip.open(p, "rb") as f:
                while f.read(1024**2):
                    pass
            return
        except Exception as e:
            print("invalid", e)
            return
    with requests.get(u, stream=True, timeout=100) as r:
        r.raise_for_status()
        n = int(r.headers["Content-Length"])
        print(name, n, r.headers.get("Last-Modified"), flush=True)
    chunk = 12 * 1024**2
    with p.with_suffix(".part").open("wb") as ff:
        ff.truncate(n)

        def retrieve(i):
            a = i * chunk
            b = min(a + chunk, n)
            for trial in range(4):
                try:
                    with requests.get(
                        u,
                        headers={"Range": f"bytes={a}-{b - 1}"},
                        stream=True,
                        timeout=120,
                    ) as r:
                        assert r.status_code == 206, r.status_code
                        assert r.headers["Content-Range"].startswith(
                            f"bytes {a}-{b - 1}/"
                        )
                        v = r.content
                        assert len(v) == b - a
                        os.pwrite(ff.fileno(), v, a)
                        print(name, i, flush=True)
                        return
                except Exception as e:
                    print("retry", repr(e), flush=True)
                    time.sleep(3 + trial)
            raise IOError(i)

        with cf.ThreadPoolExecutor(5) as ex:
            list(ex.map(retrieve, range((n + chunk - 1) // chunk)))
    with gzip.open(p.with_suffix(".part"), "rb") as f:
        while f.read(1024**2):
            pass
    p.with_suffix(".part").rename(p)


if __name__ == "__main__":
    for name in ["UnnObs", "CmtObs", "itf"]:
        fetch(name, ("ECS/MPCAT-OBS/" if name != "itf" else "ITF/") + name + ".txt.gz")
