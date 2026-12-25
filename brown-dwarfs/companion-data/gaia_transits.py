"""Export valid Gaia RVS transits with quality flags, including the alternate J0844 reference."""
from collections import Counter
from decimal import Decimal
from math import isfinite
from pathlib import Path

from inventory import read, save
from j0844 import A2
from rv_archive import RV_OUTLIER


def export():
    catalogue = {row["source_id"]: row for row in read("results/gaia_rv.csv")}
    [alternate] = read("raw/alternate_rvs.csv")
    assert alternate["source_id"] == A2 and alternate["rv_single_method_used"] == "1"
    catalogue[A2] = dict(
        name="J0844+1208 A2",
        role="alternate reference",
        single_method=alternate["rv_single_method_used"],
        status="transit RV",
    )
    out = []
    for origin in sorted(Path("raw").glob("transits*.csv")) + [Path("raw/rv_j0844_rvs.csv")]:
        for row in read(origin):
            sid = row["source_id"]
            if origin.name == "rv_j0844_rvs.csv" and sid != A2:
                continue
            if row["rv_validity_flag"].lower() != "true":
                continue
            rv, err = [float(row[k] or "nan") for k in ("radial_velocity", "radial_velocity_error")]
            if not (isfinite(rv) and isfinite(err) and err > 0):
                continue
            star = catalogue[sid]
            flag = int(row["outlier_status"] or "-1")
            assert -1 <= flag <= 15
            t = Decimal(row["obs_time_rv"])
            assert t.is_finite()
            out.append(
                dict(
                    source_id=sid,
                    name=star["name"],
                    role=star["role"],
                    transit_id=row["transit_id"],
                    solution_id=row["solution_id"],
                    bjd_tcb=t + Decimal("2455197.5"),
                    obs_time_rv=row["obs_time_rv"],
                    rv_kms=row["radial_velocity"],
                    sigma_kms=row["radial_velocity_error"],
                    status=star["status"],
                    single_method=star["single_method"],
                    rv_outlier="unknown" if flag == -1 else "yes" if flag in RV_OUTLIER else "no",
                    **{
                        k: row[k]
                        for k in (
                            "outlier_status",
                            "rv_outlier_probability",
                            "rv_outlier_condition",
                            "rv_validity_flag",
                            "rv_assumed_sb2",
                            "radial_velocity_status",
                            "expected_sig_to_noise",
                        )
                    },
                    origin=str(origin),
                )
            )
    out.sort(key=lambda r: (int(r["source_id"]), r["bjd_tcb"], r["transit_id"]))
    assert len(out) == len({(r["source_id"], r["transit_id"]) for r in out})
    by_star = Counter(r["source_id"] for r in out)
    for sid, star in catalogue.items():
        if sid != A2:
            assert by_star[sid] == int(star["valid"])
    print(len(out), "valid transits on", len(by_star), "objects")
    print(Counter((r["role"], r["rv_outlier"]) for r in out))
    save("results/gaia_transits.csv", out)


if __name__ == "__main__":
    export()
