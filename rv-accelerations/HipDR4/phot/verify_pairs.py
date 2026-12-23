"""Check both component columns directly, without a candidate-neighbour prefilter."""

from extras import *


def main():
    q = "select source_id,source_id_secondary,solution_type,separation,separation_au from gaiadr4.nss_resolved_pair where source_id in (IDS) or source_id_secondary in (IDS)"
    jobs = [
        ("extra/directpairs" + str(i), x.source_id.iloc[i : i + 1400].tolist(), q)
        for i in range(0, len(x), 1400)
    ]
    with Pool(2) as p:
        y = list(p.map(lambda j: attempt(j, 4), jobs))
    assert not any(u is None for u in y)
    a = pd.concat(y).drop_duplicates()
    a.to_csv("resolved_direct.csv", index=False)
    print("pairs", len(a), a.solution_type.value_counts())
    b = pd.read_csv("resolved.csv")
    ids = lambda u: set(zip(u.source_id, u.source_id_secondary))
    print("direct pairs only", len(ids(a) - ids(b)), "neighbour method only", len(ids(b) - ids(a)))


if __name__ == "__main__":
    main()
