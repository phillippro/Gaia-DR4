"""Harmonize selected physical, inclination-independent mass limits for reuse.

Keep orbit shape, dynamical mass convention, alternatives and status explicit.
This table excludes RV-only m sin i conversions and recovery thresholds.
"""
from inventory import read, save

INDI = {"Ba": "6412596012147286784", "Bb": "6412596012148550528"}
SCR = "6439125097428575360"
G196 = "824017070904063488"


def compile_table():
    catalog = {r["source_id"]: r for r in read("results/targets_plus.csv")}
    rows = []

    def add(
        sid,
        dataset,
        model,
        primary,
        period,
        ecc,
        nphase,
        phase,
        confidence,
        host,
        fixed,
        axis,
        mass,
        origin,
        key,
        notes="",
        empty=False,
    ):
        row = catalog[sid]
        status = "ok"
        if empty:
            status = "empty confidence region"
        elif not mass or float(mass) > float(host) * (0.5 if fixed else 1.0):
            status = "beyond equal masses"
        rows.append(
            dict(
                target=row["name"],
                source_id=sid,
                reference_id=row["reference_id"],
                dataset=dataset,
                setup=model,
                nominal=primary,
                period_d=period,
                ecc=ecc,
                n_phase=nphase,
                phase_at_bound=phase,
                confidence=confidence,
                mass_basis_mj=host,
                fixed_subsystem_total=fixed,
                upper_mas=axis,
                upper_mj=mass if status == "ok" else "",
                status=status,
                note=notes,
                origin="results/" + origin + ".csv",
                origin_key=key,
            )
        )

    j = read("results/joint_limits.csv")
    by_id = {r["id"]: r for r in j}
    fine = {r["id"]: r for r in read("results/luhman_edge.csv")}

    def joint(r, sweep=False):
        sid = r["source_id"]
        is_total = r["fixed_total"] == "True"
        origin = "joint_limits"
        key = r["id"]
        phase = r["phase"] if float(r["ecc"]) else ""
        what = "Gaia + HST + relative RV" if is_total and int(r["n_relative"]) else "Gaia + RV"
        if is_total and not int(r["n_relative"]):
            what = "Gaia + relative RV"
        msg = (
            "64 periastron phases sampled"
            if sweep
            else ("Periastron phase fixed" if phase else "Circular, any phase and inclination")
        )
        radius = r["joint_upper_mas"]
        mass = r["joint_upper_mj"]
        if key in fine:
            origin = "luhman_edge"
            mass = fine[key]["upper_mj"]
            radius = float(mass) * float(fine[key]["semimajor_mas_per_mj"])
        add(
            sid,
            what,
            r["setup"],
            r["setup"] == "nominal",
            r["period"],
            r["ecc"],
            64 if sweep else 1,
            phase,
            0.99,
            r["host_mj"],
            is_total,
            radius,
            mass,
            origin,
            key,
            msg,
            r["status"] == "empty",
        )

    for r in j:
        if r["selection"] != "phase grid":
            joint(r)
    for r in read("results/joint_phase_grid.csv"):
        joint(by_id[r["witness_id"]], True)
    for i, r in enumerate(read("results/indi_final_bounds.csv"), start=1):
        n = int(r["n_phase"])
        msg = (
            "Both dwarfs can have a signal at this period"
            if r["setting"] == "two signals"
            else ("64 periastron phases sampled" if n > 1 else "One dark companion")
        )
        add(
            INDI[r["host"]],
            "Gaia + NACO + HST + JWST + FORS2",
            r["setting"],
            r["setting"] == "combined",
            r["day"],
            r["ecc"],
            n,
            r["phase"] if n > 1 else "",
            0.99,
            r["mass_basis_mj"],
            True,
            r["axis_99"],
            r["mass_99"],
            "indi_final_bounds",
            "row " + str(i),
            msg,
        )
    for i, r in enumerate(read("results/scr_bounds.csv"), start=1):
        for host in (45, 75):
            what = "Gaia + published imaging" if r["variant"] == "original" else "Gaia + imaging"
            add(
                SCR,
                what,
                r["variant"],
                r["variant"] == "joint" and host == 45,
                r["day"],
                0.0,
                1,
                "",
                0.99,
                host,
                False,
                r["axis_99"],
                r["mass_99_" + str(host)],
                "scr_bounds",
                "row " + str(i),
                "Circular orbit on B with specified visible mass",
            )
    for i, r in enumerate(read("results/g196_fixed.csv"), start=1):
        if not r["assumed_host_mj"]:
            continue
        add(
            G196,
            "Gaia",
            r["model"],
            r["model"] == "B minus A",
            r["period_d"],
            r["e"],
            1,
            "",
            0.95,
            r["assumed_host_mj"],
            False,
            r["axis_upper95"],
            r["axis_upper95_mj"],
            "g196_fixed",
            "row " + str(i),
            "Conservative 95 percent projected-axis bound",
        )
    assert len({r["source_id"] for r in rows}) == 9
    assert len(rows) == 554
    return sorted(
        rows,
        key=lambda r: (
            r["target"],
            not r["nominal"],
            float(r["period_d"]),
            float(r["ecc"]),
            r["setup"],
        ),
    )


if __name__ == "__main__":
    values = compile_table()
    save("results/mass_limits.csv", values)
    print(
        len(values),
        "limits and diagnostic cases on",
        len(set(r["source_id"] for r in values)),
        "components.",
    )
