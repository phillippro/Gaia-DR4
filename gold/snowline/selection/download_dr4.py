"""Optional refresh of public AIP and ESA inputs. The offline analyses do not call this."""
import argparse
import csv
from pathlib import Path
import shutil
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import os

from dr4_epochs import TABLES, SETS, sources
from frames import DEFAULT_ARCHIVE, raw, require

ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
AIP = "https://gaia.aip.de/"
META = "source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,tentative_parallax_bias,pmra,pmdec,radial_velocity,radial_velocity_error,rv_used_in_astrometry,ruwe,ipd_frac_multi_peak,ipd_frac_odd_win,ipd_gof_harmonic_amplitude,visibility_periods_used"
NSS = "source_id,solution_type,subtype,bit_index,gof,significance,flags,parallax,parallax_error,period,period_error,eccentricity,eccentricity_error,semi_major_axis,semi_major_axis_error,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,inclination,inclination_error,astrometric_n_good_obs_al"
MULTI = "source_id,solution_type,subtype,bit_index,gof,significance,flags,parallax,parallax_error,period,period_error,eccentricity,eccentricity_error,semi_major_axis,semi_major_axis_error,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,inclination,inclination_error,astrometric_n_good_obs_al,period2,period2_error,eccentricity2,eccentricity2_error,semi_major_axis2,semi_major_axis2_error,astrometric_jitter"
FLAME = """SELECT g.source_id,g.parallax,g.parallax_error,g.tentative_parallax_bias,g.phot_g_mean_mag,g.bp_rp,x.mass_flame,x.mass_flame_lower,x.mass_flame_upper,x.flags_flame,x.evolstage_flame,x.teff_gspphot,x.ag_gspphot,x.lum_flame,x.lum_flame_lower,x.lum_flame_upper,x.logg_flame_model,x.mh_flame_model,r.mass_flame_spec,r.mass_flame_spec_lower,r.mass_flame_spec_upper,r.flags_flame_spec,r.evolstage_flame_spec,r.lum_flame_spec FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.ap_xp AS x ON g.source_id=x.source_id LEFT OUTER JOIN gaiadr4.ap_rvs AS r ON g.source_id=r.source_id WHERE g.source_id IN ({values})"""


def refresh_ids():
    d = raw(DEFAULT_ARCHIVE)[0]
    sample = d[d.clean & d.o_ok & d.o_flag_bits.eq(0) & (d.d <= 500)].sort_index()
    require(len(sample) == 8274, "Candidate extract changed")
    return list(map(int, sample.index))


def reply(url, params=None):
    body = None if params is None else urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(
        url, data=body, headers={"User-Agent": "Gaia-Snowline-replication/1"}
    )
    with urllib.request.urlopen(req, timeout=180) as fp:
        return fp.read()


def completed(endpoint, params):
    tree = ET.fromstring(reply(endpoint, dict(params, PHASE="RUN")))
    jobid = tree.findtext("{*}jobId")
    if not jobid:
        raise ValueError("Service returned no UWS identifier")
    key = endpoint + "/" + jobid
    print("Public UWS job", key, flush=True)
    for _ in range(240):
        time.sleep(15)
        phase = reply(key + "/phase").decode().strip()
        if phase == "COMPLETED":
            return key
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(reply(key + "/error").decode()[:800])
    raise RuntimeError("Archive job exceeded one hour")


def epochs(ids, path):
    if path.exists():
        return
    require(0 < len(ids) <= 1000, "AIP anonymous query limit")
    query = (
        "SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ("
        + ",".join(map(str, ids))
        + ")"
    )
    key = completed(
        AIP + "tap/async",
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query, MAXREC=1000),
    )
    delivery = completed(
        AIP + "uws/data-delivery", dict(job_id=key.split("/")[-1], table_name="epoch_astrometry")
    )
    tmp = path.with_suffix(".tmp")
    with urllib.request.urlopen(delivery + "/results/result", timeout=1800) as src, tmp.open(
        "wb"
    ) as out:
        shutil.copyfileobj(src, out, 1024 ** 2)
    with tmp.open("rb") as doc:
        doc.seek(-256, 2)
        require(b"</VOTABLE>" in doc.read(), "Truncated VOTable")
    os.replace(tmp, path)


def tap(ids, folder, key, query, n):
    for j in range(0, len(ids), n):
        path = folder / ("%s%04d.csv" % (key, j))
        if path.exists():
            continue
        chosen = ids[j : j + n]
        q = query.format(values=",".join(map(str, chosen)))
        url = (
            ESA
            + "?"
            + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        )
        body = reply(url)
        rows = csv.DictReader(body.decode("utf-8").splitlines())
        require("source_id" in rows.fieldnames and len(rows.fieldnames) > 3, "Bad DR4 response")
        seen = [int(r["source_id"]) for r in rows]
        require(set(seen) <= set(chosen), "ESA returned an unexpected source")
        if key in ("meta", "ap"):
            require(sorted(seen) == sorted(chosen), "Missing or duplicate ESA sources")
        path.write_bytes(body)
        print(path, len(seen), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--archive", type=Path, required=True, help="Fresh subdirectory for archive files"
    )
    p.add_argument(
        "--only",
        nargs="+",
        choices=["epochs", "meta", "nss", "ap"],
        default=["epochs", "meta", "nss", "ap"],
    )
    a = p.parse_args()
    h = sources()
    for tag in SETS:
        folder = a.archive / tag
        folder.mkdir(exist_ok=True, parents=True)
        ids = list(map(int, h.index[h["sample"].eq(tag)]))
        if "epochs" in a.only:
            epochs(ids, folder / ("delivery2.vot" if tag == "target" else "delivery.vot"))
        for key, table in TABLES.items():
            if ("meta" if key == "meta" else "nss") not in a.only:
                continue
            cols = META if key == "meta" else (MULTI if key.startswith("multi") else NSS)
            query = "SELECT " + cols + " FROM gaiadr4." + table + " WHERE source_id IN ({values})"
            tap(ids, folder, key, query, 100 if key in ("meta", "nss") else 150)
        if "nss" in a.only:
            cols = "source_id,combination_method,m1_ref,flag,m1,m1_lower,m1_upper,m2,m2_lower,m2_upper,fluxratio,fluxratio_lower,fluxratio_upper,exoplanet_candidate_hrd_proba,lowmass_candidate_hrd_proba"
            for key, table in [("masses", "nss_masses"), ("extra", "nss_masses_supp")]:
                query = (
                    "SELECT " + cols + " FROM gaiadr4." + table + " WHERE source_id IN ({values})"
                )
                tap(ids, folder, key, query, 150)
    if "epochs" in a.only or "meta" in a.only:
        from boundary import expanded

        folder = a.archive / "edge"
        folder.mkdir(exist_ok=True, parents=True)
        ids = list(map(int, expanded().query("not original").index))
        if "epochs" in a.only:
            epochs(ids, folder / "delivery.vot")
        if "meta" in a.only:
            tap(
                ids,
                folder,
                "meta",
                "SELECT " + META + " FROM gaiadr4.gaia_source WHERE source_id IN ({values})",
                150,
            )
    if "ap" in a.only:
        folder = a.archive / "flame"
        folder.mkdir(exist_ok=True, parents=True)
        tap(refresh_ids(), folder, "ap", FLAME, 150)
