from extras import *


def main():
    Path("extra").mkdir(exist_ok=True)
    Path("small").mkdir(exist_ok=True)
    for table, where in [
        ("nss_two_body_orbit", " where source_id in (IDS)"),
        ("nss_two_body_orbit_supp", " where source_id in (IDS)"),
    ]:
        q = (
            "select source_id,solution_type,period,period_error,eccentricity,flags from gaiadr4."
            + table
            + where
        )
        jobs = [
            ("extra/" + table + f"{i:05d}", x.source_id.iloc[i : i + 900].tolist(), q)
            for i in range(0, len(x), 900)
        ]
        with Pool(2) as p:
            y = list(p.map(lambda j: attempt(j, 3), jobs))
        assert not any(t is None for t in y)
        y = pd.concat([z for z in y if len(z)], ignore_index=True)
        assert y.source_id.isin(x.source_id).all()
        y.to_csv("small/" + table + ".csv", index=False)
        print(table, len(y))


if __name__ == "__main__":
    main()
