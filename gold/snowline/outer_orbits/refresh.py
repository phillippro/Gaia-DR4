"""Optionally refresh public source data in a separate directory. Never contact a service offline."""
import argparse
from pathlib import Path
import subprocess
import sys

from prepare_orbits import IDS, prepare
from hires import prepare as prepare_hires
from baseline_inputs import HGCA_URL
from download_dr4 import epochs, ESA, META

CLS = (
    "https://codeload.github.com/leerosenthalj/CLSI/tar.gz/689d49178f8cab5a0c8d5291035786423c530953"
)
HERE = Path(__file__).resolve().parent


def fetch(cache, out, hip, download):
    cache.mkdir(exist_ok=True, parents=True)
    out.mkdir(exist_ok=True, parents=True)
    survey = cache / "cls_paper.tar.gz"
    cat = cache / "hgca_github.fits"
    d = cache / "joint"
    d.mkdir(exist_ok=True)
    csv = cache / "wgmeta.csv"
    if download:
        for name, url in [(cat, HGCA_URL), (survey, CLS)]:
            subprocess.run(["curl", "-fL", "--retry", "2", url, "-o", str(name)], check=True)
        ids = [i[1] for i in IDS.values()]
        sql = (
            "SELECT "
            + META
            + " FROM gaiadr4.gaia_source WHERE source_id IN ("
            + ",".join(map(str, ids))
            + ")"
        )
        subprocess.run(
            [
                "curl",
                "-fL",
                "--retry",
                "2",
                "-G",
                ESA,
                "--data-urlencode",
                "LANG=ADQL",
                "--data-urlencode",
                "REQUEST=doQuery",
                "--data-urlencode",
                "FORMAT=csv",
                "--data-urlencode",
                "QUERY=" + sql,
                "-o",
                str(csv),
            ],
            check=True,
        )
        epochs(ids, d / "delivery.vot")
    prepare(d, csv, cat, hip, survey, out)
    prepare_hires(cache, out, download)
    inv = out / "inventory"
    inv.mkdir(exist_ok=True)

    def call(script, *args):
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(HERE / "inventory" / script),
                *map(str, args),
                "--out",
                str(inv),
            ]
            + (["--download"] if download else []),
            check=True,
        )

    call("import_five.py", "--t", cache, "--hip", hip, "--hgca", cat)
    call("harps_n.py", "--source", cache / "aaps3")
    call("secondary.py", "--t", cache, "--reduce-only")
    call("crossings.py", "--source", cache / "cls_new.tar")
    call("entry_inputs.py", "--t", cache, "--hip", hip)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--hip", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    if args.out.exists():
        p.error("Use a fresh --out directory")
    fetch(**vars(args))
