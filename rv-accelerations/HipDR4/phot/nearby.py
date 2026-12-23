from extras import *
import re, time


def main():
    y = pd.read_csv("multi.csv")
    ids = set(y.source_id)
    for v in y.related_sources:
        ids.update(map(int, re.findall(r"\d+", str(v))))
    ids = sorted(ids)
    print("target+partners", len(ids))
    q = "select source_id,source_id_secondary,solution_type,separation,separation_au from gaiadr4.nss_resolved_pair where source_id in (IDS)"
    jobs = [("extra/pairs" + str(i), ids[i : i + 800], q) for i in range(0, len(ids), 800)]
    with Pool(2) as p:
        y = list(p.map(lambda j: attempt(j, 3), jobs))
    assert not any(u is None for u in y)
    y = pd.concat(y)
    a = y[y.source_id.isin(x.source_id) | y.source_id_secondary.isin(x.source_id)]
    a.to_csv("resolved.csv", index=False)
    print("pairs", len(a), a.solution_type.value_counts())


if __name__ == "__main__":
    main()
