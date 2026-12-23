from stars import *


def fetch(q, n, f):
    for m in ["get", "post", "post"]:
        try:
            y, h = read(q, n=n, method=m)
            assert len(y) < n
            print(f, len(y), flush=True)
            return y, h
        except Exception as e:
            print(str(e)[:250])
            time.sleep(2)
    raise RuntimeError(q[:160])


if __name__ == "__main__":
    Path("small").mkdir(exist_ok=True)
    h = pd.read_csv("../parent.csv")
    for name in ["nss_multiple_orbits", "nss_multiple_orbits_supp"]:
        f = Path("small") / (name + ".csv")
        if f.exists():
            continue
        q = f"select source_id,solution_type,period,period2,period_error,period2_error,eccentricity,eccentricity2,flags from gaiadr4.{name}"
        d, sha = fetch(q, 35000, name)
        cut = d[d.source_id.isin(h.source_id)]
        cut.to_csv(f, index=False)
        f.with_suffix(".json").write_text(json.dumps(dict(q=q, n=len(d), m=len(cut), sha256=sha)))
    q = "select table_name,column_name,unit,description from TAP_SCHEMA.columns where table_name in ('gaiadr4.nss_two_body_orbit','gaiadr4.nss_multiple_orbits','gaiadr4.resolved_pair_orbit','gaiadr4.rv_combined_orbital_solutions','gaiadr4.rv_constrained_multiple_systems','gaiadr4.rv_constrained_single_systems','gaiadr4.nss_acceleration_astro') and column_name in ('period','period1','period2','ra','dec')"
    d, sha = fetch(q, 100, "units")
    d.to_csv("small/units.csv", index=False)
