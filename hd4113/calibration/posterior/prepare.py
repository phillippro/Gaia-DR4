"""Cache the public Hipparcos reference and field-star sample, preserving existing inputs."""
import csv
from pathlib import Path
import subprocess
from urllib.parse import urlencode

from frame import URL, solution

DIR = Path(__file__).resolve().parents[1] / "work" / "posterior"
HIP_URL = (
    URL.split("?")[0]
    + "?"
    + urlencode(
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 1 * FROM public.hipparcos_newreduction WHERE hip=3391",
        )
    )
)


def verify(path, controls):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if controls:
        if len(rows) < 100 or len(rows) >= 12000 or any(int(r["hip"]) == 3391 for r in rows):
            raise ValueError("Check field-star query and archive limits")
        print("Selected controls", solution(path)["n"], "of", len(rows))
    elif len(rows) != 1 or int(rows[0]["hip"]) != 3391 or int(rows[0]["sn"]) != 5:
        raise ValueError("Expected the single-star Hipparcos-2 entry for HIP 3391")


def main(*, offline=False):
    DIR.mkdir(exist_ok=True, parents=True)
    for name, url in [("hipcat.csv", HIP_URL), ("controls.csv", URL)]:
        path = DIR / name
        if path.exists():
            verify(path, name == "controls.csv")
            continue
        if offline:
            raise FileNotFoundError(path)
        tmp = path.with_suffix(".csv.part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "2",
                "--connect-timeout",
                "30",
                "--max-time",
                "300",
                url,
                "-o",
                str(tmp),
            ],
            check=True,
        )
        verify(tmp, name == "controls.csv")
        tmp.replace(path)


if __name__ == "__main__":
    main()
