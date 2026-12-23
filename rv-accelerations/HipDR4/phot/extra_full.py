from extras import *
import sys, os


def compute(key):
    n = 900
    jobs = [
        (
            "extra/" + key + (f"{i//n:02d}" if i else ""),
            x.source_id.iloc[i : i + n].tolist(),
            templates[key],
        )
        for i in range(0, len(x), n)
    ]
    with Pool(3) as p:
        y = list(p.map(lambda job: attempt(job, retry=3), jobs))
    if any(z is None for z in y):
        raise RuntimeError("missing chunk")
    if key == "stellar":
        out = pd.concat(
            [
                pd.read_csv(
                    k[0] + ".csv", dtype={"flags_flame": "string", "flags_flame_spec": "string"}
                )
                for k in jobs
            ]
        )
    else:
        out = pd.concat(y)
    if "g.source_id" in templates[key]:
        assert set(out.source_id) == set(x.source_id)
    else:
        assert out.source_id.isin(x.source_id).all()
    out.to_csv(key + ".csv", index=False)
    print("complete", key, len(out), out.source_id.nunique())


if __name__ == "__main__":
    compute(sys.argv[1])
