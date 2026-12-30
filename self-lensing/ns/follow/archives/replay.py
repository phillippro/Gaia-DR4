"""Replay the dated public archive checks. No authentication used."""

import hashlib, io, csv, re, os, json, sys, time
from pathlib import Path
from urllib.parse import urljoin
import requests

BASE = Path(__file__).resolve().parent
P = Path(os.getenv("ARC_CACHE", BASE / "cache"))


def catalog(q):
    url = q["url"]
    with requests.Session() as s:
        r = s.get(url, timeout=50)
        r.raise_for_status()
        if "login" in r.url:
            raise RuntimeError("login_required")
        token = re.search(r'name="csrf_token" value="([^"]+)"', r.text).group(1)
        action = (
            re.search(r'<form method="post".*?action="([^"]+)', r.text).group(1).strip()
        )
        cols = re.findall(r'name="showcol"[^>]+value="([^"]+)"[^>]* checked', r.text)
        args = {
            "pos.type": "cone",
            "pos.racenter": q["ra"],
            "pos.deccenter": q["dec"],
            "pos.radius": "18",
            "output.fmt": "csv",
            "csrf_token": token,
        }
        files = [(k, (None, v)) for k, v in args.items()] + [
            ("showcol", (None, v)) for v in cols
        ]
        res = s.post(
            urljoin(r.url, action), files=files, headers={"Referer": r.url}, timeout=75
        )
        res.raise_for_status()
        assert "csv" in res.headers.get("content-type", "")
        return res.content


def read(q):
    f = P / q["filename"]
    if f.exists():
        return f.read_bytes()
    if "--offline" in sys.argv:
        raise FileNotFoundError
    if "_dr12_" in f.name or "_dr13_" in f.name:
        data = catalog(q)
    else:
        for i in range(3):
            r = requests.get(q["url"], timeout=75)
            if r.ok or r.status_code != 503:
                break
            time.sleep(2)
        r.raise_for_status()
        data = r.content
    assert data and not data.lstrip().startswith(b"<")
    f.write_bytes(data)
    return data


def table(q, b):
    k = q["filename"]
    if k.endswith(".gz"):
        assert b.startswith(b"\x1f\x8b")
        return ""
    x = b.decode("utf-8-sig")
    if k.endswith(".json"):
        return "Sectors " + ",".join(
            str(int(t["sector"])) for t in json.loads(x)["results"]
        )
    if k.endswith(".tsv"):
        assert "#Name: " in x and "#INFO\tError" not in x
        if k == "field.tsv":
            return ""
        return len(re.findall(r"^\s*\d+\.\d+\t", x, re.M))
    return len([s for s in x.splitlines() if s and not s.startswith("#")]) - 1


def main():
    P.mkdir(parents=True, exist_ok=True)
    queries = {x["filename"]: x for x in csv.DictReader((BASE / "queries.csv").open())}
    with (P / "replay.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["filename", "result", "same_digest", "sha256"])
        for q in csv.DictReader((BASE / "sources.csv").open()):
            k = q["filename"]
            if "--uv" in sys.argv and k in queries:
                continue
            q.update(queries.get(k, {}))
            try:
                b = read(q)
                result = table(q, b)
                sha = hashlib.sha256(b).hexdigest()
                print(k, result, flush=True)
                w.writerow([k, result, sha == q["sha256"], sha])
            except Exception as ex:
                print(k, type(ex).__name__, flush=True)
                w.writerow([k, "unavailable: " + type(ex).__name__, "", ""])


if __name__ == "__main__":
    main()
