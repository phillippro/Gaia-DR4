"""Recheck ASAS-SN and ZTF at the new astrometry+RV ephemerides; exclude TESS information."""

from ground import *


def run():
    d = pd.read_csv(BASE.parent / "results/epoch_fit.csv")
    both = targets().drop_duplicates("source_id")
    results = []
    manifest = []
    for sid in d[d.p_cross > 0].source_id:
        x = np.load(BASE.parent / "chains" / f"{sid}.npz")["x"]
        row = next(both[both.source_id == sid].itertuples())
        ok = []
        for survey in ["ASAS-SN", "ZTF"]:
            try:
                z, meta = source(row, survey)
                manifest.append(meta)
                if len(z):
                    ok.append(z)
            except Exception as err:
                print(sid, survey, type(err), str(err)[:110], flush=True)
                manifest.append(
                    dict(source_id=sid, survey=survey, status=type(err).__name__)
                )
        if ok:
            st = diagnostics(pd.concat(ok), x, sid, "combined")
            results.append(st)
            print(sid, st["n"], st.get("night_z"), flush=True)
    pd.DataFrame(results).to_csv(
        BASE / "joint_ground.csv", index=False, float_format="%.9g"
    )
    pd.DataFrame(manifest).to_csv(
        BASE / "joint_manifest.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    run()
