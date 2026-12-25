"""Build an exact-cadence test and two explicitly approximate cadence transfers."""
import argparse
from hashlib import sha1, sha256
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"
sys.path.insert(0, str(HERE.parent / "eccentricity"))
from catalogue import DEFAULT_ARCHIVE, raw, select, require  # noqa: E402

COMMIT = "90359cd1e0169e15730e90cedb4ce2149b37d736"


def verify_sources(root):
    table = pd.read_csv(INPUT / "source_blobs.tsv", sep="\t")
    require(len(table) == table.path.nunique() == 45, "Incomplete source manifest")
    for entry in table.itertuples(index=False):
        buf = (root / entry.path).read_bytes()
        require(
            sha1(b"blob " + str(len(buf)).encode() + b"\0" + buf).hexdigest()
            == entry.git_blob_sha1,
            "Unexpected source file " + entry.path,
        )


def unit(ra, dec):
    lon, lat = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])


def sky(source_id):
    """Unit vectors of HEALPix order-12 NESTED cell centres from integer Gaia IDs."""
    ind = np.asarray(source_id, dtype=np.int64) >> 35
    ns = 4096
    face, sub = np.divmod(ind, ns * ns)
    i = sum(((sub >> (2 * j)) & 1) << j for j in range(12))
    k = sum(((sub >> (2 * j + 1)) & 1) << j for j in range(12))
    jr = np.repeat([2, 3, 4], 4)[face] * ns - i - k - 1
    nr = np.minimum(np.minimum(jr, 4 * ns - jr), ns)
    z = np.where(
        jr < ns,
        1.0 - (nr / ns) ** 2 / 3,
        np.where(jr > 3 * ns, (nr / ns) ** 2 / 3 - 1.0, (2 * ns - jr) * 2.0 / (3 * ns)),
    )
    jp = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])[face]
    return unit(45 * (jp + (i - k) / nr), np.degrees(np.arcsin(z)))


def angular(chord):
    return np.degrees(2 * np.arcsin(np.minimum(1.0, chord * 0.5)))


def candidates():
    cats, gold = raw(DEFAULT_ARCHIVE)
    s = select(cats, gold)
    return s[s.mass_mj.ge(5) & s.mass_mj.lt(20) & s.flag_bits.eq(0)].copy()


def extra_hip(root, output):
    # An observed cross-check only. No NSS label influences injection selection.
    hd = root / "rv-accelerations/HipDR4"
    ids = pd.read_csv(output / "hip_reference.tsv", sep="\t", index_col="source_id").index
    h = pd.read_csv(hd / "phot/hosts.csv", index_col="source_id")
    p = pd.read_csv(hd / "parent.csv", index_col="source_id")
    c = h.loc[ids, ["M1_lo", "M1_hi", "M1_origin", "nss_orbit", "no_prior_known"]].copy()
    c["nss_ast_orbit"] = p.loc[ids, "nss_ast_orbit"]
    c.to_csv(output / "hip_aux.tsv", sep="\t")


def build(root, dest):
    import gaiamock.dr4 as dr

    verify_sources(root)
    output = dest
    output.mkdir(parents=True, exist_ok=True)
    hd = root / "rv-accelerations/HipDR4"
    vd = root / "gjcc-multipeak/v06"
    hip = pd.read_csv(hd / "phot/hosts.csv", index_col="source_id")
    pos = pd.read_csv(hd / "parent.csv", index_col="source_id")[["ra", "dec", "pmra", "pmdec"]]
    pub = pd.read_csv(hd / "phot/openorbit.csv", index_col="source_id")
    base = hip.join(pos)
    require(
        hip.index.is_unique and pos.index.is_unique and pub.index.is_unique, "Duplicate HipDR4 ID"
    )
    require(
        len(base) == 10307 and np.array_equal(base.openorbit, base.index.isin(pub.index)),
        "HipDR4 census",
    )
    exact = base[
        base.clean_host & base.M1.between(0.6, 1.4) & base.plx_cmd.ge(2) & base.bp_rp.notna()
    ]
    require(len(exact) == 1164, "Stellar cuts changed")
    parts = [pd.read_parquet(p) for p in sorted((hd / "al").glob("*.parquet"))]
    obs = pd.concat(parts, ignore_index=True).sort_values(["source_id", "t", "transit_id"])
    require(
        set(obs.source_id) == set(base.index)
        and not obs.duplicated(["source_id", "transit_id"]).any(),
        "Mismatch in the cadence archive",
    )
    ranges = obs.groupby("source_id", sort=True).size()
    obs_index = np.r_[0, np.cumsum(ranges.values)]
    arrays = {k: obs[k].to_numpy() for k in ["t", "psi", "pf", "y", "sig", "tmpl", "transit_id"]}
    # The astrometric reference direction is local to the donor series. No observed
    # displacement or error from a donor enters a different star's model.
    base = base.reindex(ranges.index)
    coord = unit(base.ra, base.dec)
    shift = angular(np.linalg.norm(coord - sky(base.index), axis=1))
    print("HEALPix separation in deg (median, maximum)", np.median(shift), np.max(shift))
    require(np.median(shift) < 0.01 and np.max(shift) < 0.05, "Unexpected source-ID sky positions")
    tree = cKDTree(coord)
    field = pd.read_csv(vd / "external/layout.csv.gz", index_col="source_id", dtype={"region": str})
    real = pd.read_csv(vd / "observed.csv.gz", index_col="source_id", dtype={"region": str})
    require(
        field.index.is_unique and real.index.is_unique and field.index.isin(real.index).all(),
        "Field lookup failed",
    )
    field = field[field.m1_msun.between(0.6, 1.4) & field.distance_pc.between(0, 500)].copy()
    r = real.loc[field.index]
    require(
        (r.region == field.region).all() and np.allclose(field.G, r.G) and r.oo_error.isna().all(),
        "Bad field census",
    )
    field["n"] = r.n
    field["admitted"] = r.oo
    field["status"] = r.status
    field["admitted_days"] = r.oo_period.where(r.oo.eq(1))
    require(len(field) == 735 and field.admitted.sum() == 52, "Changed field sample")
    field.drop(columns=["cells"]).sort_index().to_csv(
        output / "field.csv.gz", compression={"method": "gzip", "mtime": 0}
    )
    # Exclude measured companion properties from every simulation input.
    target = candidates().set_index("source_id")[["host_msun", "distance_pc"]]
    require(len(target) == 461, "Unexpected target count")
    cmd = pd.read_csv(vd / "external/host/dwarf_G.csv").sort_values("m_msun")
    bright = base[base.phot_g_mean_mag.lt(6) & base.bp_rp.notna()].copy()
    bright["smed"] = obs.groupby("source_id").sig.median().reindex(bright.index)
    stars = []
    pieces = {k: [] for k in ("t", "psi", "pf", "transit_id", "sigma", "y", "tmpl")}
    off = [0]

    def add(design, sid, index, mass, dist, g, color, n_requested, reg, separation):
        direct = design == "hip"
        donor = int(ranges.index[index])
        sl = np.arange(obs_index[index], obs_index[index + 1])
        if n_requested > 0 and len(sl) > n_requested:
            rng = np.random.default_rng([25122026, int(sid)])
            sl = np.sort(rng.choice(sl, n_requested, replace=False))
        n = len(sl)
        k = dr.k_for_fit(g, color)[0]
        for key in ("t", "psi", "pf", "transit_id"):
            pieces[key].append(arrays[key][sl])
        if direct:
            require(donor == sid, "Matched the wrong direct cadence")
            sig = arrays["sig"][sl]
            # HipDR4/reduce_al.py has already applied k. Undo it at fit time.
            y = arrays["y"][sl]
            tmpl = arrays["tmpl"][sl]
            require(
                np.allclose(
                    tmpl,
                    dr.field_template(arrays["t"][sl], arrays["transit_id"][sl], color),
                    atol=1e-9,
                    rtol=1e-6,
                ),
                "Template mismatch",
            )
            ipd = hip.at[sid, "ipd_frac_multi_peak"]
        else:
            err = float(dr.formal_epoch_error(g, color))
            if not np.isfinite(err):
                require(g < 6, "Missing error calibration outside bright regime")
                # The simulation grid has no cells for two bright targets. Estimate the
                # per-transit scale from ten bright HipDR4 stars close in G and colour.
                near = (
                    ((bright.phot_g_mean_mag - g) ** 2 + 0.25 * (bright.bp_rp - color) ** 2)
                    .nsmallest(10)
                    .index
                )
                err = bright.loc[near, "smed"].median() / k
            sig = np.full(n, k * err)
            y = tmpl = np.full(n, np.nan)
            ipd = np.nan
        require(
            np.isfinite(sig).all() and sig.min() > 0 and n > 12,
            "Invalid epoch uncertainties or counts",
        )
        for key, val in [("sigma", sig), ("y", y), ("tmpl", tmpl)]:
            pieces[key].append(val)
        off.append(off[-1] + n)
        stars.append(
            dict(
                star=len(stars),
                design=design,
                source_id=int(sid),
                donor_id=donor,
                region=reg,
                sky=int(sid) // (1 << 59),
                separation_deg=separation,
                n_target=n_requested,
                n=n,
                host_msun=mass,
                distance_pc=dist,
                g=g,
                color=color,
                k=k,
                ipd=ipd,
                median_sigma_mas=np.median(sig),
            )
        )

    for sid, x in exact.sort_index().iterrows():
        add(
            "hip",
            sid,
            ranges.index.get_loc(sid),
            x.M1,
            1000.0 / x.plx_cmd,
            x.phot_g_mean_mag,
            x.bp_rp,
            int(ranges.loc[sid]),
            "",
            0.0,
        )
    for design, table in [("field", field), ("target", target)]:
        table = table.sort_index()
        dist, ix = tree.query(sky(table.index), k=40)
        ang = angular(dist)
        for j, (sid, x) in enumerate(table.iterrows()):
            if design == "field":
                m, d, g, n, reg = x.m1_msun, x.distance_pc, x.G, int(x.n), x.region
                count = ranges.values[ix[j]]
                # Prefer sufficient visits within a few degrees. Never create visits.
                score = (
                    ang[j] ** 2
                    + (6 * np.log(count / n)) ** 2
                    + (18 * np.minimum(0, count / n - 1)) ** 2
                )
                loc = int(np.argmin(score))
            else:
                m, d, n, reg, loc = x.host_msun, x.distance_pc, 0, "", 0
                g = np.interp(m, cmd.m_msun, cmd.M_G_monotone) + 5 * np.log10(d / 10.0)
            color = np.interp(m, cmd.m_msun, cmd.bp_rp)
            add(design, sid, ix[j, loc], m, d, g, color, n, reg, ang[j, loc])
    frame = pd.DataFrame(stars)
    require(not frame.duplicated(["design", "source_id"]).any(), "Duplicate test host")
    frame.to_csv(output / "hosts.tsv", sep="\t", index=False)
    np.savez_compressed(
        output / "transits.npz", offsets=off, **{k: np.concatenate(v) for k, v in pieces.items()}
    )
    pr = pub.reindex(exact.sort_index().index)[["period_days", "flag_bits"]].copy()
    pr["published"] = pr.index.isin(pub.index).astype(int)
    pr.to_csv(output / "hip_reference.tsv", sep="\t")
    extra_hip(root, output)
    print(
        frame.groupby("design")[
            ["host_msun", "g", "n", "separation_deg", "median_sigma_mas"]
        ].median()
    )
    print("Donors", frame.groupby("design").donor_id.nunique().to_dict())
    print("Field transits retained", frame.query('design=="field"').n.sum(), "of", field.n.sum())
    for name in ["hosts.tsv", "transits.npz", "field.csv.gz", "hip_reference.tsv", "hip_aux.tsv"]:
        print(name, sha256((output / name).read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True, help="Gaia-DR4 snapshot " + COMMIT)
    p.add_argument("--out", type=Path, default=INPUT)
    opt = p.parse_args()
    build(opt.source, opt.out)
