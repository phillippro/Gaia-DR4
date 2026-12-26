"""Analyse a frozen or freshly retrieved catalog without requesting any data."""
import argparse
import csv
import hashlib
import io
from collections import defaultdict
from pathlib import Path

from positions import compare_positions
from visits import (HALF_WIDTH, controls_and_injections, describe, grb_change,
                    group_visits, reference, window)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TARGETS = "gw_grbsn_2014_2020.csv"
SUMMARY = "gaia_dr4_gw_grbsn_summary.csv"
TRANSITS = "gaia_dr4_gw_grbsn_transits.csv"
NULLS = "gaia_dr4_gw_grbsn_null_controls.csv"
AGN = "GW_AGN_FLARE"
OUTPUTS = ("targets", "visits", "gw_pairs", "sensitivity", "controls",
           "injections", "grb_changes", "position_checks")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def index(rows):
    result = {}
    for r in rows:
        key = r["target_id"]
        if not key or key in result:
            raise ValueError(f"Invalid or repeated target {key}")
        result[key] = r
    return result


def load(data):
    catalog = index(read(data / TARGETS))
    summary = index(read(data / SUMMARY))
    if catalog.keys() != summary.keys():
        raise ValueError("Summary does not cover target catalog")
    pairs = defaultdict(list)
    pair_ids = set()
    for p in read(DATA / "agn_pairs.csv"):
        key = p["target_id"]
        identity = key, p["gw_id"]
        if (identity in pair_ids or catalog[key]["category"] != AGN
                or "1" not in (p["in_table2_3d"], p["in_table3_2d"])):
            raise ValueError(f"Invalid GW pairing {identity}")
        pair_ids.add(identity)
        pairs[key].append(p)
    phot = defaultdict(list)
    seen = set()
    for row in read(data / TRANSITS):
        key = row["target_id"]
        unique = key, row["transit_id"]
        if (row["source_id"] != summary[key]["gaia_source_id"]
                or not row["source_id"].isdigit() or not row["transit_id"].isdigit()
                or unique in seen):
            raise ValueError(f"Incorrect source or repeated transit {unique}")
        seen.add(unique)
        phot[key].append(row)
    for key, t in catalog.items():
        if len(phot[key]) != int(summary[key]["n_transits_total"]):
            raise ValueError(f"{key}: inconsistent transit count")
        if t["category"] == AGN and not any(
                p["gw_id"] == t["gw_or_grb"] and float(p["trigger_mjd"]) == float(t["trigger_mjd"])
                for p in pairs[key]):
            raise ValueError(f"{key}: missing original pairing")
    return catalog, summary, phot, pairs


def verify_snapshot():
    """Check the exact inputs, independently of optional figures or results."""
    hashes = {path: digest for digest, path in
              (line.split("  ", 1) for line in (ROOT / "SHA256SUMS").read_text().splitlines())}
    for name in (TARGETS, SUMMARY, TRANSITS, NULLS, "agn_pairs.csv", "grb_positions.csv"):
        if hashlib.sha256((DATA / name).read_bytes()).hexdigest() != hashes["data/" + name]:
            raise ValueError(f"Snapshot checksum failed for {name}")


def build(data=DATA):
    catalog, summary, phot, pairs = load(data)
    out = {k: [] for k in OUTPUTS}
    out["position_checks"] = compare_positions(catalog, summary, read(DATA / "grb_positions.csv"))
    for tid, t in catalog.items():
        s = summary[tid]
        sid = s["gaia_source_id"]
        agn = t["category"] == AGN
        trigger, peak, z = map(float, (t["trigger_mjd"], t["peak_mjd"], t["z"]))
        vs = group_visits(phot[tid])
        if agn:
            cutoff = min(float(p["trigger_mjd"]) for p in pairs[tid]) - 120
            baseline = [v for v in vs if v.mjd < cutoff]
            selected = window(vs, peak)
        else:
            cutoff = trigger - 120
            baseline = [v for v in vs if v.mjd < cutoff]
            end = 30 if t["category"] == "GW_KN" else 120
            selected = [v for v in vs if -1 <= v.mjd - trigger <= end]
        ref = reference(baseline)
        diag = describe(selected, ref, peak)
        if not sid:
            status = "no_catalog_match"
        elif not vs:
            status = "no_photometry"
        elif not selected:
            status = "window_unsampled"
        elif not ref:
            status = "total_light_only"
        else:
            status = "baseline_available"
        for v in vs:
            color, cerr = v.color()
            out["visits"].append(dict(
                target_id=tid, source_id=sid, mjd=v.mjd, n_transits=v.n,
                dt_obs_d=v.mjd-trigger, dt_rest_d=(v.mjd-trigger)/(1+z),
                dt_peak_d=v.mjd-peak, baseline=int(v in baseline),
                in_window=int(v in selected), g_flux=v.g.flux, g_err=v.g.err,
                g_mag=v.g.mag("g"), g_mag_err=v.g.mag_err, bp_rp=color, bp_rp_err=cerr,
                score=ref.score(v) if ref else None))
        row = dict(target_id=tid, category=t["category"], source_id=sid, sep_arcsec=s["sep_arcsec"],
                   status=status, n_total_transits=len(phot[tid]), n_total_visits=len(vs),
                   n_baseline=len(baseline), baseline_before_mjd=cutoff,
                   ref_flux=ref.flux if ref else None, ref_scatter=ref.scatter if ref else None,
                   **diag, n_controls=None, n_equal_or_higher=None, n_count_matched=None,
                   n_matched_equal_or_higher=None, control_max=None)
        out["targets"].append(row)
        if not agn:
            if t["category"].startswith("GRB") and len(selected) >= 2:
                change = grb_change(tid, selected, z)
                if change:
                    out["grb_changes"].append(change)
            continue
        for pair in pairs[tid]:
            t0 = float(pair["trigger_mjd"])
            post = [v for v in vs if 0 <= v.mjd - t0 <= 220]
            out["gw_pairs"].append(dict(
                **pair, original_pair=int(t["gw_or_grb"] == pair["gw_id"]),
                peak_delay_d=peak-t0, n_post_220=len(post),
                n_peak_post_trigger=sum(v.mjd >= t0 for v in selected),
                max_post_score=max((ref.score(v) for v in post), default=None) if ref else None,
                n_pre30=sum(-30 <= v.mjd - t0 < 0 for v in vs)))
        for days in (0.5, 1.0, 2.0):
            alt = group_visits(phot[tid], days)
            alt_ref = reference([v for v in alt if v.mjd < cutoff])
            for half in (15, 30, HALF_WIDTH, 60):
                out["sensitivity"].append(dict(
                    target_id=tid, visit_days=days, half_width_d=half,
                    **describe(window(alt, peak, half), alt_ref, peak)))
        for shift in (0, HALF_WIDTH):
            controls, sims = controls_and_injections(tid, baseline, cutoff,
                                                      float(t["tg_days"]), shift)
            out["controls"].extend(controls)
            out["injections"].extend(sims)
            if shift == 0:
                sampled = [c for c in controls if c["max_score"] is not None]
                same = [c for c in sampled if c["n_visits"] == len(selected)]
                row.update(n_controls=len(sampled), n_count_matched=len(same),
                           control_max=max((c["max_score"] for c in sampled), default=None))
                if diag["max_score"] is not None:
                    for attr, pool in (("n_equal_or_higher", sampled),
                                       ("n_matched_equal_or_higher", same)):
                        if pool:
                            row[attr] = sum(c["max_score"] >= diag["max_score"] for c in pool)
    return out


def encode(rows):
    buffer = io.StringIO()
    if rows:
        writer = csv.DictWriter(buffer, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 7) if isinstance(v, float) else v for k, v in row.items()})
    return buffer.getvalue().encode("utf-8")


def export(tables, out, check=False):
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        path = out / (name + ".csv")
        binary = encode(rows)
        if check:
            if path.read_bytes() != binary:
                raise ValueError(f"Reproduction failed for {path}")
        else:
            path.write_bytes(binary)
        print(f"{name:16s} {len(rows):4d} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--check", action="store_true", help="Compare against existing tables without writing")
    parser.add_argument("--plot", action="store_true", help="Also render the science figure with matplotlib")
    args = parser.parse_args()
    frozen = args.data.resolve() == DATA
    out = args.out or (ROOT / "results" if frozen else args.data / "results")
    if out.resolve() == DATA or (not frozen and out.resolve() == ROOT / "results"):
        parser.error("Use a separate directory for new results")
    if args.check and args.plot:
        parser.error("--check is read-only")
    if frozen:
        verify_snapshot()
    tables = build(args.data)
    export(tables, out, args.check)
    if args.plot:
        from plot_visits import plot
        plot(tables, out / "visit_diagnostics.png")


if __name__ == "__main__":
    main()
