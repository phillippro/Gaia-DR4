"""Rescan original MPC gzip streams without requiring the phase-1 linkage."""

from common import *
import subprocess, requests, hashlib, concurrent.futures as cf, time

url = "https://data.minorplanetcenter.net/iau/"


def stream(name):
    local = C / (name + ".txt.gz")
    remote = url + ("ITF/" if name == "itf" else "ECS/MPCAT-OBS/") + local.name
    if local.exists():
        with local.open("rb") as f:
            while v := f.read(8388608):
                yield v
        return
    r = requests.get(remote, headers={"Range": "bytes=0-3"}, timeout=60)
    r.raise_for_status()
    n = int(r.headers["Content-Range"].split("/")[-1])
    stamp = r.headers.get("Last-Modified")
    print(name, remote, n, stamp, flush=True)
    chunk = 12 * 1024**2

    def fetch(i):
        a = i * chunk
        b = min(n, a + chunk)
        for delay in [0, 2, 4, 6, 10]:
            time.sleep(delay)
            try:
                resp = requests.get(
                    remote, headers={"Range": f"bytes={a}-{b - 1}"}, timeout=140
                )
                if (
                    resp.status_code == 206
                    and resp.headers.get("Last-Modified") == stamp
                    and resp.headers["Content-Range"] == f"bytes {a}-{b - 1}/{n}"
                    and len(resp.content) == b - a
                ):
                    return resp.content
            except requests.RequestException:
                pass
        raise IOError((name, i))

    nblock = (n + chunk - 1) // chunk
    with cf.ThreadPoolExecutor(5) as pool:
        pending = {}
        for i in range(nblock):
            for k in range(i, min(i + 8, nblock)):
                if k not in pending:
                    pending[k] = pool.submit(fetch, k)
            if i % 25 == 0:
                print(name, i, nblock, flush=True)
            yield pending.pop(i).result()


if __name__ == "__main__":
    tmp = C / "p2"
    tmp.mkdir(exist_ok=True)
    sel[["tid", "tutc", "ra", "dec"]].to_csv(
        tmp / "positions.txt", sep=" ", header=False, index=False
    )
    subprocess.run(
        ["g++", "-O3", str(P / "src" / "clip.cpp"), "-lz", "-o", str(tmp / "clip")],
        check=True,
    )
    for name in sys.argv[1:] or ["itf", "UnnObs", "CmtObs"]:
        h = hashlib.sha256()
        with (tmp / (name + ".local")).open("wb") as out:
            proc = subprocess.Popen(
                [str(tmp / "clip"), str(tmp / "positions.txt")],
                stdin=subprocess.PIPE,
                stdout=out,
                stderr=subprocess.PIPE,
            )
            for block in stream(name):
                h.update(block)
                proc.stdin.write(block)
            proc.stdin.close()
            msg = proc.stderr.read().decode()
            assert proc.wait() == 0, msg
        print(name, h.hexdigest(), msg, flush=True)
        (O / (name + "_digest.txt")).write_text(h.hexdigest() + " " + msg)
        df = pd.read_csv(
            tmp / (name + ".local"),
            sep="|",
            names="tid t ra dec station tag mag band ref".split(),
            dtype={"station": str, "tag": str, "ref": str},
            keep_default_na=False,
        )
        df.to_csv(O / (name + "_local.csv.gz"), index=False)
