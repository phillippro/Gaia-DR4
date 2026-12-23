from pathlib import Path
import requests, sys, xml.etree.ElementTree as E, concurrent.futures as cf

base = Path(__file__).resolve().parents[1]
folders = dict(
    s="Solar_system/SsoSource",
    o="Solar_system/SsoObservation",
    b="Performance_verification/OnboardSsoAfDetection",
    c="Auxiliary/CommandedScanLaw",
    g="Auxiliary/GaiaGap",
    a="Auxiliary/OnboardDetectionAfXp",
)
cdn = "https://cdn.gea.esac.esa.int/"


def listing(k):
    p = base / "queries" / ("list_" + k + ".xml")
    if not p.exists():
        r = requests.get(
            "https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=Gaia/gdr4/"
            + folders[k]
            + "/&delimiter=/",
            timeout=65,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    root = E.fromstring(p.read_bytes())
    return [
        (x.findtext("{*}Key"), int(x.findtext("{*}Size")))
        for x in root.findall("{*}Contents")
    ]


def show(k):
    l = listing(k)
    print(k, len(l), l[:4], l[-3:], flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(5) as e:
        list(e.map(show, sys.argv[1:] or folders))


def urls(k):
    f = base / "queries" / f"files_{k}.txt"
    path = cdn + "Gaia/gdr4/" + folders[k] + "/"
    if not f.exists():
        r = requests.get(path + "_data_file_sizes.txt", timeout=60)
        r.raise_for_status()
        f.write_bytes(r.content)
    return [
        (path + a[2:], int(b))
        for a, b in (row.split() for row in f.read_text().splitlines())
    ]


def get(task):
    import time

    u, n = task
    p = Path("cache") / u.split("/")[-1]
    p.parent.mkdir(exist_ok=True)
    if p.exists() and p.stat().st_size == n:
        return p
    for t in range(3):
        try:
            st = time.time()
            with requests.get(u, stream=True, timeout=130) as r:
                r.raise_for_status()
                with p.with_suffix(".part").open("wb") as ff:
                    for block in r.iter_content(512 * 1024):
                        ff.write(block)
                assert p.with_suffix(".part").stat().st_size == n, (
                    p.with_suffix(".part").stat().st_size
                )
                p.with_suffix(".part").rename(p)
                print(p.name, n, round(time.time() - st, 1), flush=True)
                return p
        except Exception as ex:
            print("failed", p.name, repr(ex), flush=True)
            time.sleep(2 + t * 3)
    raise IOError(p)
