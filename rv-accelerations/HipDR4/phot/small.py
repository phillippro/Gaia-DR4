from stars import *
from concurrent.futures import as_completed

x = pd.read_csv("../parent.csv")
cats = {
    "gaia_exoplanet_candidates": 9595,
    "resolved_pair_orbit": 480,
    "rv_combined_orbital_solutions": 163,
    "rv_constrained_multiple_systems": 165,
    "rv_constrained_single_systems": 546,
    "bh_two_body_orbit": 126,
    "nss_vim_fl": 3775,
    "nss_non_linear_spectro": 79653,
    "nss_resolved_pair_supp": 5666,
}


def run(name):
    f = Path("small") / (name + ".csv")
    if f.exists():
        return
    cols = "*"
    if name == "nss_non_linear_spectro":
        cols = "source_id,solution_type"
    if name == "nss_vim_fl":
        cols = "source_id,solution_type"
    if name == "nss_resolved_pair_supp":
        cols = "source_id,source_id_secondary,solution_type,separation,separation_au"
    q = "select " + cols + " from gaiadr4." + name
    old = {"nss_non_linear_spectro": "spec", "nss_vim_fl": "vim"}.get(name)
    for attempt in range(4):
        try:
            if old and Path("extra/" + old + ".csv").exists():
                y = pd.read_csv("extra/" + old + ".csv")
                m = json.loads(Path("extra/" + old + ".json").read_text())
                h = m["sha256"]
                q = m["q"]
            else:
                y, h = read(q, n=200000, method="get")
            assert len(y) == cats[name]
            print(name, len(y), y.columns[:10].tolist(), flush=True)
            keep = y.source_id.isin(x.source_id)
            if "source_id_secondary" in y:
                keep |= y.source_id_secondary.isin(x.source_id)
            print("kept", name, int(keep.sum()), flush=True)
            y[keep].to_csv(f, index=False)
            f.with_suffix(".json").write_text(
                json.dumps(dict(q=q, n=len(y), m=int(keep.sum()), sha256=h))
            )
            return
        except Exception as e:
            print(name, repr(e))
            time.sleep(3 + attempt)
    raise RuntimeError(name)


if __name__ == "__main__":
    Path("small").mkdir(exist_ok=True)
    with Pool(2) as p:
        list(p.map(run, cats))
