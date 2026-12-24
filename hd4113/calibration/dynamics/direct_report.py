"""Compare fourth-order integrations with IAS15 and WHFast orbit-resolving runs."""
import json
import numpy as np
from fourth import fourth_parameters, integrate4
from secular import OUT, take, load, subset


def comparisons():
    out = {}
    for mode in ("ias15", "whfast"):
        report = json.loads((OUT / (mode + ".json")).read_text())
        records = []
        for case in ("global", "nohip"):
            d = load(case)
            sub = [
                row
                for row in report["individual"]
                if row["case"] == case and (mode == "ias15" or row["dt"] == -0.004)
            ]
            idx = [row["index"] for row in sub]
            states = fourth_parameters(take(d, idx))
            if mode == "whfast":
                assert np.array_equal(idx, subset(d, 24, 143))
                states[:, 13] = 0.0  # Match the Newtonian gravity used by WHFast.
            years = sub[0]["planned"]
            nstep = 1001 if mode == "ias15" else 501
            r = integrate4(states, years=-years, tol=2.0e-12, samples=nstep)
            for j, record in enumerate(sub):
                i = record["index"]
                n = int(r["samples"][j])
                s = r["track"][j, :n, :]
                ecc = np.linalg.norm(s[:, 3:6], axis=1)
                angle = np.rad2deg(
                    np.arccos(
                        np.clip(
                            np.sum(s[:, :3] * s[:, 6:9], axis=1)
                            / (
                                np.linalg.norm(s[:, :3], axis=1)
                                * np.linalg.norm(s[:, 6:9], axis=1)
                            ),
                            -1.0,
                            1.0,
                        )
                    )
                )

                def error(k):
                    return abs(record["direct_" + k] - record["secular_" + k])

                row = dict(
                    index=i,
                    case=case,
                    label=record["label"],
                    third_min=record["secular_min"],
                    fourth_min=float(r["emin"][j]),
                    direct_min=record["direct_min"],
                    third_min_error=error("min"),
                    third_max_error=error("max"),
                    fourth_min_error=abs(record["direct_min"] - float(r["emin"][j])),
                    fourth_max_error=abs(record["direct_max"] - float(r["emax"][j])),
                    direct_stop=record["direct_end"] < years - 1.0,
                    fourth_stop=bool(r["duration"][j] < years - 1.0),
                    fourth_stop_time=float(r["duration"][j]),
                    direct_end=record["direct_end"],
                )
                if mode == "ias15":
                    key = f"ias15_{case}_{record['label']}"
                    with np.load(OUT / (key + ".npz")) as data:
                        ref = data["direct"]
                        assert data["idx"] == i
                        tmin = int(np.argmin(ref[:, 1]))
                        m = min(len(ref), n)
                        diff = ref[:m, 1] - ecc[:m]
                        row.update(
                            direct_tmin=float(ref[tmin, 0]),
                            direct_at_min_i=float(ref[tmin, 2]),
                            current_i=float(ref[0, 2]),
                            current_e=float(ref[0, 1]),
                            fourth_max_abs_de=float(max(abs(diff))),
                            fourth_rms_de=float(np.sqrt(np.mean(diff ** 2))),
                            fourth_max_abs_di=float(max(abs(ref[:m, 2] - angle[:m]))),
                            third_rms_de=record["rms_de"],
                        )
                        np.savez_compressed(
                            OUT / (key + "_fourth.npz"),
                            e=ecc,
                            i=angle,
                            years=np.arange(n) * data["step"],
                        )
                records.append(row)
        metrics = {
            k: np.percentile([v[k] for v in records], [50, 90, 100]).tolist()
            for k in records[0]
            if k.endswith(("error", "rms_de", "max_abs_de", "max_abs_di"))
        }
        out[mode] = dict(
            n=len(records),
            percentiles_50_90_100=metrics,
            individual=records,
            same_stop=sum(x["direct_stop"] == x["fourth_stop"] for x in records),
        )
        print(mode, len(records), "stops", out[mode]["same_stop"], metrics)
    (OUT / "direct_check.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    comparisons()
