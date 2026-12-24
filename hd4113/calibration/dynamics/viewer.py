"""Build the self-contained private inspector for posterior trajectories and forecasts."""
import json
import numpy as np
from secular import OUT, HERE


def rounded(a):
    return np.round(a, 6).tolist()


def payload():
    tables = json.loads((OUT / "imaging.json").read_text())
    scans = json.loads((OUT / "astrometry.json").read_text())["scan_tests"]["all"]
    angles = json.loads((OUT / "apsides.json").read_text())
    out = dict(
        displacement_mas=float(np.linalg.norm(scans["mean"][:2])),
        withheld_pa=tables["SPHERE"]["nosp"]["H2"]["predicted_angle"][2],
        dates=list(tables["forecasts"]["global"]),
        forecast=tables["forecasts"],
        models={},
        traces={},
    )
    for case in ["global", "nohip", "nosp"]:
        with np.load(OUT / f"{case}_fourth.npz") as z:
            levels = np.arange(1, 91) / 100
            low = [int(np.count_nonzero(z["emin"] < t)) for t in levels]
            full = [
                int(np.count_nonzero((z["emin"] < t) & (z["duration"] > 9999999))) for t in levels
            ]
            model = dict(
                libration=angles[case]["groups"]["libration"]["n"],
                low=low,
                uninterrupted=full,
                n=len(z["idx"]),
                close=int(np.count_nonzero(z["duration"] < 9999999)),
            )
        with np.load(OUT / f"{case}_cold4.npz") as z:
            model["high"] = int(np.count_nonzero(z["emax"] >= 0.9))
        out["models"][case] = model
    for case in ["global", "nohip"]:
        for example in ["cold", "typical", "close"]:
            key = f"{case}_{example}"
            with np.load(OUT / f"ias15_{key}.npz") as z:
                t = z["direct"]
            with np.load(OUT / f"ias15_{key}_fourth.npz") as z:
                out["traces"][key] = dict(
                    time=rounded(t[:, 0] / 1000),
                    ecc=rounded(t[:, 1]),
                    angle=rounded(t[:, 2]),
                    peri=rounded(t[:, 3]),
                    model=rounded(z["e"]),
                )
    return out


def main():
    page = (HERE / "viewer.html").read_text()
    assert page.count("/*DATA*/") == 1
    doc = page.replace(
        "/*DATA*/null", json.dumps(payload(), separators=(",", ":"), allow_nan=False)
    )
    (OUT / "HD4113.html").write_text(doc)


if __name__ == "__main__":
    main()
