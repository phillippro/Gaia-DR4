"""Search the VIRAC2 main and rejected sets and obtain VISTA image cutouts."""
import json
from math import cos, hypot, radians
from pathlib import Path

from inventory import FOCUS, read, save
from queries import catalog, query, urlencode


def match(plan=False):
    g = catalog()
    found = []
    for p in sorted(Path("raw").glob("vir2_*SOURCES_*.csv")):
        rows = read(p)
        for s in json.loads(Path("queries", p.stem + ".json").read_text())["targets"]:
            t = g[s]

            def dist(r):
                dt = float(r["ref_epoch"]) - float(t["ref_epoch"])
                x = (float(r["ra"]) - float(t["ra"])) * cos(
                    radians(float(t["dec"]))
                ) * 3600 - float(t["pmra"] or 0) * dt / 1000
                y = (float(r["de"]) - float(t["dec"])) * 3600 - float(t["pmdec"] or 0) * dt / 1000
                return hypot(x, y)

            r = min(rows, key=dist, default=None)
            ok = r is not None and dist(r) < 0.5
            reject = "REJECTED" in p.stem
            out = dict(
                source_id=s,
                name=t["name"],
                rejected=int(reject),
                distance_arcsec=dist(r) if r else "",
                matched=int(ok),
                gaia_parallax=t["parallax"],
                gaia_pmra=t["pmra"],
                gaia_pmde=t["pmdec"],
            )
            if ok:
                out.update(
                    {
                        k: r[k]
                        for k in "sourceid astfit_epochs astfit_params duplicate ref_epoch ra de parallax parallax_error pmra pmra_error pmde pmde_error phot_ks_mean_mag uwe".split()
                        if k in r
                    }
                )
                if plan:
                    course = "REJECTED_" if reject else ""
                    query(
                        "virac_lc_" + r["sourceid"],
                        "esoCat",
                        "SELECT * FROM safcat.VVVX_VIRAC_V2_"
                        + course
                        + "LC WHERE sourceid="
                        + r["sourceid"],
                        group=[s],
                        limit=10000,
                    )
            found.append(out)
    save("results/virac_matches.csv", found)
    return found


def cutouts():
    g = catalog()
    for j in [2, 5]:
        s = FOCUS[j]
        a = g[s]
        b = g[a["links"]]
        x = (float(a["ra"]) + float(b["ra"])) * 0.5
        y = (float(a["dec"]) + float(b["dec"])) * 0.5
        radius = 0.018 if j == 5 else 0.013
        q = f"SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,phot_rp_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x:.7f},{y:.7f},{1.52*radius:.7f}))"
        query(f"vista_field_{j}", "gaia", q, group=[s, b["source_id"]])
        for r in read(f"raw/widefield_{j}.csv"):
            if (
                r["dataproduct_type"] != "image"
                or r["obs_collection"] not in ("VVVX", "VHS", "VMC")
                or float(r["s_fov"]) < 1.8
                or float(r["t_exptime"]) > 800
            ):
                continue
            dp = r["dp_id"]
            k = f"vcut_{j}_{int(float(r['t_min']))}_{r['filter']}_{dp[-6:].replace('.','')}"
            url = "https://dataportal.eso.org/dataPortal/soda/sync?" + urlencode(
                dict(ID="ivo://eso.org/ID?" + dp, CIRCLE=f"{x:.7f} {y:.7f} {radius}")
            ).replace("+", "%20")
            query(k, "eso", url=url, ext="fits", group=[s, b["source_id"]])
            p = Path("queries", k + ".json")
            m = json.loads(p.read_text())
            m["dp_id"] = dp
            p.write_text(json.dumps(m, indent=2) + "\n")


if __name__ == "__main__":
    import sys

    generate = "--plan" in sys.argv
    match(generate)
    if generate:
        cutouts()


def pawprints():
    # Individual pawprints give a detector-by-detector check on tiled VMC astrometry.
    g = catalog()
    s = FOCUS[5]
    a = g[s]
    b = g[a["links"]]
    x = (float(a["ra"]) + float(b["ra"])) * 0.5
    y = (float(a["dec"]) + float(b["dec"])) * 0.5
    for r in read("raw/widefield_5.csv"):
        if (
            r["dataproduct_type"] != "image"
            or r["obs_collection"] != "VMC"
            or float(r["s_fov"]) > 1.8
            or float(r["t_exptime"]) > 410
        ):
            continue
        dp = r["dp_id"]
        k = f"paw_5_{int(float(r['t_min']))}_{r['filter']}_{dp[-6:].replace('.','')}"
        url = "https://dataportal.eso.org/dataPortal/soda/sync?" + urlencode(
            dict(ID="ivo://eso.org/ID?" + dp, CIRCLE=f"{x:.7f} {y:.7f} 0.018")
        ).replace("+", "%20")
        query(k, "eso", url=url, ext="fits", group=[s, b["source_id"]])
        p = Path("queries", k + ".json")
        m = json.loads(p.read_text())
        m["dp_id"] = dp
        p.write_text(json.dumps(m, indent=2) + "\n")


def skymapper():
    import queries

    queries.URL["skymapper"] = "https://api.skymapper.nci.org.au/public/tap/sync"
    g = catalog()
    for j in [2, 4, 5]:
        s = FOCUS[j]
        for table, suffix, cols in [
            (
                "dr4.photometry",
                "detections",
                "object_id,image_id,ccd,filter,ra_img,decl_img,flags,nimaflags,imaflags,mag_psf,e_mag_psf,class_star,fwhm,elong",
            )
        ]:
            p = f"1=CONTAINS(POINT('ICRS',ra_img,decl_img),CIRCLE('ICRS',{g[s]['ra']},{g[s]['dec']},0.00333333))"
            query(
                f"sm_{suffix}_{j}",
                "skymapper",
                "SELECT " + cols + " FROM " + table + " WHERE " + p,
                limit=2000,
                group=[s],
            )
