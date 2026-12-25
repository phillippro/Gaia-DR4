"""Prepare public archive requests. Use one GET at a time at a given service."""
import json
from pathlib import Path
from urllib.parse import urlencode

from inventory import read

URL = {
    "eso": "https://archive.eso.org/tap_obs/sync",
    "gaia": "https://gea.esac.esa.int/tap-server/tap/sync",
    "aip": "https://gaia.aip.de/tap/sync",
    "esoCat": "https://archive.eso.org/tap_cat/sync",
    "viz": "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
    "simbad": "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    "gavo": "https://dc.g-vo.org/tap/sync",
    "irsa": "https://irsa.ipac.caltech.edu/TAP/sync",
    "cadc": "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
    "koa": "https://koa.ipac.caltech.edu/TAP/sync",
    "mast": "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync",
    "mastHST": "https://mast.stsci.edu/vo-tap/api/v0.1/hst/sync",
}
BASE = Path("queries")


def query(key, server, sql="", limit=None, url=None, group=None, ext="csv", fmt="csv"):
    if url is None:
        sql = " ".join(sql.split())
        params = dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=sql)
        if limit is not None:
            params["MAXREC"] = str(limit)
        url = URL[server] + "?" + urlencode(params)
    path = BASE / (key + ".json")
    rec = dict(key=key, service=server, url=url, path="raw/" + key + "." + ext)
    if sql:
        rec["adql"] = sql
    if limit:
        rec["limit"] = limit
    if group:
        rec["targets"] = list(group)
    path.write_text(json.dumps(rec, indent=2) + "\n")


def chunks(t, n):
    for i in range(0, len(t), n):
        yield t[i : i + n]


def initial():
    src = read("input/sources.csv")
    ids = [r["source_id"] for r in src]
    cols = (
        "source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,ruwe,"
        "radial_velocity_origin,radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,"
        "rv_invalid_reason,rv_assumed_sb2,grvs_mag,rv_expected_sig_to_noise"
    )
    for i, g in enumerate(chunks(ids, 78)):
        query(
            f"catalog_{i:02d}",
            "gaia",
            f"SELECT {cols} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(g)})",
            group=g,
        )
    query(
        "hd206893",
        "gaia",
        "SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',326.34174117,-12.78335241,0.0014722222))",
    )
    query(
        "koa_fields",
        "koa",
        "SELECT table_name,column_name FROM TAP_SCHEMA.columns WHERE table_name LIKE 'koa_%'",
    )


if __name__ == "__main__":
    initial()


def catalog():
    g = {r["source_id"]: r for p in sorted(Path("raw").glob("catalog_*.csv")) for r in read(p)}
    s = {r["source_id"]: r for r in read("input/sources.csv")}
    assert g.keys() == s.keys()
    return {k: {**r, **g[k]} for k, r in s.items()}


def rvs():
    cat = catalog()
    for i, g in enumerate(chunks(list(cat), 48)):
        url = (
            "https://gea.esac.esa.int/data-server/data?ID="
            + ",".join(g)
            + "&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false"
        )
        query(f"rv_{i:02d}", "gaia", url=url, group=g, ext="dat")
    for i, g in enumerate(chunks([s for s, r in cat.items() if r["radial_velocity_origin"]], 56)):
        query(
            f"rorbit_{i:02d}",
            "gaia",
            f"SELECT * FROM gaiadr4.rvs_two_body_orbit WHERE source_id IN ({','.join(g)})",
            group=g,
        )
        query(
            f"rmean_{i:02d}",
            "gaia",
            f"SELECT * FROM gaiadr4.all_source_rvs WHERE source_id IN ({','.join(g)})",
            group=g,
        )


def schedule():
    cat = catalog()
    return sorted(
        cat.values(),
        key=lambda r: (
            int(r["focus"] or "10")
            if r["focus"] or r["role"] in ("primary", "benchmark")
            else 15
            if r["role"] == "search"
            else 20,
            r["name"],
        ),
    )


def groups(n, declimits=(-90, 90)):
    """Responses are rematched at the observation date. Avoid redundant pointings to close pairs."""
    import math

    pointings = []
    for r in schedule():
        if not declimits[0] <= float(r["dec"]) <= declimits[1]:
            continue
        ra, dec = float(r["ra"]), float(r["dec"])
        motion = math.hypot(float(r["pmra"] or 0), float(r["pmdec"] or 0)) * 0.001
        for prev in pointings:
            a, b, rad, ids = prev
            if math.hypot((a - ra) * math.cos(math.radians(dec)), b - dec) * 3600 < 12:
                ids.append(r["source_id"])
                prev[2] = max(rad, 60 + int(motion * 30) + 12)
                break
        else:
            pointings.append([ra, dec, 72 + int(motion * 30), [r["source_id"]]])
    for i, g in enumerate(chunks(pointings, n)):
        yield i, [(f"{a:.7f}", f"{d:.7f}", f"{rad/3600:.7f}") for a, d, rad, ids in g], [
            s for a, d, rad, ids in g for s in ids
        ]


def koa():
    info = read("raw/koa_fields.csv")
    for name in [
        "nirspec",
        "nirc2",
        "hires",
        "osiris",
        "nires",
        "kpf",
        "nirc",
        "esi",
        "mosfire",
        "lris",
        "deimos",
        "kcwi",
    ]:
        table = "koa_" + name
        available = {r["column_name"] for r in info if r["table_name"] == table}
        fields = "koaid koaimtyp ra dec object targname date_obs progid semester mjd_obs mjd elaptime slitname specres filter camera obsmode instrume".split()
        c = ",".join([s for s in fields if s in available])
        for i, centres, ids in groups(22, (-52, 90)):
            pred = " OR ".join(
                [
                    f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{d},{rad}))"
                    for a, d, rad in centres
                ]
            )
            query(
                f"k_{name}_{i:02d}",
                "koa",
                f"SELECT {c} FROM {table} WHERE {pred}",
                limit=100000,
                group=ids,
            )


def eso():
    raw = "dp_id,instrument,dp_tech,dp_type,mjd_obs,ra,dec,object,target,ob_name,ob_id,prog_id,exposure,ins_mode,slit_path,filter_path,grat_path,release_date,tel_ambi_fwhm_start"
    red = "dp_id,instrument_name,dataproduct_type,obs_collection,proposal_id,obs_title,target_name,obs_creator_did,t_min,t_max,t_exptime,s_ra,s_dec,s_fov,s_resolution,s_pixel_scale,em_res_power,snr,filter,obs_release_date,access_url"
    for i, centres, ids in groups(1, (-90, 47)):
        point = " OR ".join(
            [f"CONTAINS(s_region,CIRCLE('',{a},{d},{rad}))=1" for a, d, rad in centres]
        )
        cap = " OR ".join(
            [f"INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},{rad}))=1" for a, d, rad in centres]
        )
        query(
            f"es_{i:03d}_science",
            "eso",
            f"SELECT {raw} FROM dbo.raw WHERE dp_cat='SCIENCE' AND ({point})",
            limit=50000,
            group=ids,
        )
        query(
            f"es_{i:03d}_reduced",
            "eso",
            f"SELECT {red} FROM ivoa.ObsCore WHERE ({cap}) AND dataproduct_type IN ('spectrum','cube','timeseries')",
            limit=50000,
            group=ids,
        )


def obscore():
    fields = "obs_collection,instrument_name,obs_id,dataproduct_type,calib_level,target_name,s_ra,s_dec,s_fov,s_resolution,t_min,t_max,t_exptime,em_min,em_max,em_res_power"
    for i, centres, ids in groups(11):
        sel = " OR ".join(
            [f"INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},{rad}))=1" for a, d, rad in centres]
        )
        for server, collections in [
            ("cadc", "'GEMINI','CFHT','HST','JWST','SUBARU','UKIRT'"),
            ("mast", "'HST','JWST'"),
        ]:
            query(
                f"{server}_{i:02d}",
                server,
                f"SELECT {fields} FROM ivoa.obscore WHERE obs_collection IN ({collections}) AND ({sel})",
                limit=100000,
                group=ids,
            )


def gemini():
    for i, centres, ids in groups(1):
        a, d, r = centres[0]
        u = f"https://archive.gemini.edu/jsonsummary/ra={a}/dec={d}/sr={int(round(float(r)*3600))}/science"
        query(f"gem_{i:03d}", "gemini", url=u, group=ids, ext="json")


def mast():
    import math

    for i, centres, ids in groups(10):
        terms = []
        for a, d, rad in centres:
            ra = float(a)
            dec = float(d)
            r = float(rad) + 0.025
            w = r / math.cos(math.radians(dec))
            terms.append(
                f"(s_ra BETWEEN {ra-w:.6f} AND {ra+w:.6f} AND s_dec BETWEEN {dec-r:.6f} AND {dec+r:.6f})"
            )
        field = "obs_collection,obs_id,instrument_name,dataproduct_type,calib_level,target_name,s_ra,s_dec,s_resolution,t_min,t_max,t_exptime,em_min,em_max,em_res_power"
        query(
            f"mast_{i:02d}",
            "mast",
            f"SELECT DISTINCT {field} FROM ivoa.obscore WHERE obs_collection IN ('HST','JWST') AND ({' OR '.join(terms)})",
            limit=50000,
            group=ids,
        )


def nirps():
    query(
        "nirps_adp",
        "eso",
        "SELECT TOP 5 * FROM ivoa.ObsCore WHERE INTERSECTS(s_region,CIRCLE('ICRS',248.454394,-68.148559,0.012))=1 AND instrument_name='NIRPS'",
    )
    for i in [586, 590]:
        key = "ADP.2025-04-29T08:31:16."
        query(
            f"nirps_links{i}",
            "eso",
            url="https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?" + key + str(i),
            ext="xml",
        )
        query(
            f"nirps_ccf{i+2}",
            "eso",
            url="https://dataportal.eso.org/dataPortal/file/" + key + str(i + 2),
            ext="fits",
        )


def spectral():
    for s in ["5809399363316630912", "5809399363316632064", "4111704752334176384"]:
        u = f"https://gea.esac.esa.int/data-server/data?ID={s}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false"
        query("spec_" + s, "gaia", url=u, group=[s], ext="xml")


def rv_small():
    first = ["5809399363316630912", "5809399363316632064", "4111704752334176384"]
    rest = [
        r["source_id"]
        for r in schedule()
        if r["radial_velocity_origin"] and r["source_id"] not in first
    ]
    for i, g in enumerate([first] + list(chunks(rest, 7))):
        u = (
            "https://gea.esac.esa.int/data-server/data?ID="
            + ",".join(g)
            + "&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false"
        )
        query(f"transits_{i:02d}", "gaia", url=u, group=g)


def jwst():
    for p in (
        "nirspec_g235h-f170lp",
        "nirspec_g395h-f290lp",
        "nirspec_g140h-f100lp",
        "miri_ch1-short",
    ):
        obs = "o002" if p.startswith("nirspec") else "o001"
        out = f"jw05765-{obs}_t001_{p}_s3d.fits"
        key = "jwst_" + p.replace("-", "_")
        u = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/" + out
        query(key, "mast", url=u, ext="fits")
        tmp = BASE / (key + ".json")
        q = json.loads(tmp.read_text())
        q["path"] = "scratch/" + out
        tmp.write_text(json.dumps(q, indent=2) + "\n")


def uv():
    t = read("raw/es_001_reduced.csv")
    for r in sorted(t, key=lambda r: r["dp_id"]):
        if r["instrument_name"] != "UVES" or "RED760" not in r["obs_creator_did"]:
            continue
        if r["target_name"] == "S1510A" and not any(
            abs(float(r["t_min"]) + 0.5 - float(j["hjd_minus_2400000"])) < 0.01
            for j in read("input/controls.csv")
        ):
            continue
        rec = r["dp_id"]
        date = rec.split("T")[0].split(".")[1].replace("-", "")
        name = f"uves_{r['target_name'][-1]}_{date}_{rec[-3:]}"
        url = "https://dataportal.eso.org/dataPortal/file/" + rec
        query(name, "eso", url=url, ext="fits")


def standards():
    # Look for an independent, high-S/N late-M spectrum with the same UVES setup.
    for name, a, d in [
        ("trap", 346.6224, -5.0414),
        ("proxima", 217.3923, -62.6761),
        ("vb10", 289.2349, 5.1498),
        ("gj406", 164.12, 7.013),
        ("gjt", 154.901, -1.304),
    ]:
        query(
            "standards_" + name,
            "eso",
            f"SELECT dp_id,obs_title,obs_creator_did,target_name,em_min,em_max,snr,t_min,t_exptime,em_res_power FROM ivoa.ObsCore WHERE INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},0.044))=1 AND instrument_name='UVES' AND em_max>8.9e-7",
        )


def templates():
    for n in ["vb10", "trap", "gj406", "proxima"]:
        r = max(read(f"raw/standards_{n}.csv"), key=lambda x: float(x["snr"] or 0))
        query(
            f"template_{n}",
            "eso",
            url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
            ext="fits",
        )


def hst():
    products = [
        "hst_11593_07_acs_wfc_f814w_jb1r07_drz.fits",
        "hst_11593_57_acs_wfc_f814w_jb1r57_drz.fits",
    ]
    products += [
        r["obs_id"] + "_mos.fits"
        for r in read("raw/mast_01.csv")
        if "EPS" in r["target_name"]
        and r["instrument_name"] == "NICMOS/NIC1"
        and r["calib_level"] == "3"
    ]
    for f in products:
        key = f.split(".")[0]
        query(
            key,
            "mast",
            url="https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/" + f,
            ext="fits",
        )
        tmp = BASE / (key + ".json")
        q = json.loads(tmp.read_text())
        q["path"] = "scratch/" + f
        tmp.write_text(json.dumps(q, indent=2) + "\n")


def count_mast():
    for i in (3, 10):
        rec = json.loads((BASE / f"mast_{i:02d}.json").read_text())
        query(
            f"check_mast_{i:02d}",
            "mast",
            "SELECT COUNT(*) AS total FROM " + rec["adql"].split(" FROM ")[1],
            group=rec["targets"],
        )


def blake():
    for k in [1, 2, 3]:
        query(
            f"blake{k}",
            "vizier",
            url="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/723/684/table{k}&-out.all&-out.max=1000".format(
                k=k
            ),
            ext="tsv",
        )


def cfht():
    for path in sorted(BASE.glob("cadc_*.json")):
        rec = json.loads(path.read_text())
        sql = rec["adql"].replace("IN ('GEMINI','CFHT','HST','JWST','SUBARU','UKIRT')", "= 'CFHT'")
        query(
            rec["key"].replace("cadc", "cfht"),
            "cadc",
            sql,
            limit=rec["limit"],
            group=rec["targets"],
        )


def supplemental():
    fields = "obs_collection,instrument_name,obs_id,dataproduct_type,calib_level,target_name,s_ra,s_dec,s_fov,s_resolution,t_min,t_max,t_exptime,em_min,em_max,em_res_power"
    for i, centres, ids in groups(8, (-52, 90)):
        sel = " OR ".join(
            [
                f"CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{a},{d},{rad}))=1"
                for a, d, rad in centres
            ]
        )
        query(
            f"north_{i:02d}",
            "cadc",
            f"SELECT {fields} FROM ivoa.obscore WHERE obs_collection IN ('CFHT','SUBARU','UKIRT') AND ({sel})",
            limit=100000,
            group=ids,
        )


def rvs_templates():
    coords = [(346.6224, -5.0414), (217.3923, -62.6761), (289.2349, 5.1498), (164.12, 7.013)]
    cond = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r},{d},0.045))" for r, d in coords
    )
    query(
        "local_templates",
        "gaia",
        f"SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,radial_velocity,radial_velocity_error,grvs_mag,rv_expected_sig_to_noise FROM gaiadr4.gaia_source WHERE parallax>60 AND ({cond})",
    )


def cdraw():
    for r in read("raw/es_005_reduced.csv"):
        if r["instrument_name"] != "CRIRES" or r["obs_release_date"][:10] > "2026-12-24":
            continue
        k = "cdspec_" + str(int(float(r["t_min"]))) + "_" + r["dp_id"][-3:]
        query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"], ext="fits")


def rvs_standards():
    for name, sid in [
        ("vb10", "4293315765165489536"),
        ("gj406", "3864972938605115520"),
        ("gl752", "4293318823182081408"),
    ]:
        url = f"https://gea.esac.esa.int/data-server/data?ID={sid}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false"
        query("std_" + name, "gaia", url=url, group=[sid], ext="xml")


def highres():
    fields = "obs_collection,instrument_name,obs_id,dataproduct_type,calib_level,target_name,s_ra,s_dec,s_fov,s_resolution,t_min,t_max,t_exptime,em_min,em_max,em_res_power"
    for i, centres, ids in groups(8, (-52, 90)):
        sel = " OR ".join(
            [f"INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},{rad}))=1" for a, d, rad in centres]
        )
        query(
            f"hr_{i:02d}",
            "cadc",
            f"SELECT {fields} FROM ivoa.obscore WHERE obs_collection='CFHT' AND instrument_name IN ('SPIRou','ESPaDOnS') AND ({sel})",
            limit=100000,
            group=ids,
        )


def gemini_years():
    for i in (7, 8):
        prev = json.loads((BASE / f"gem_{i:03d}.json").read_text())
        for y1, y2 in [(2000, 2009), (2010, 2014), (2015, 2018), (2019, 2022), (2023, 2026)]:
            url = prev["url"] + f"/daterange={y1}0101-{y2}1231"
            query(f"gem_{i:03d}_{y1}", "gemini", url=url, ext="json", group=prev["targets"])


def kp():
    for key, sql in [
        ("g196", "ra BETWEEN 151.066 AND 151.100 AND dec BETWEEN 50.36 AND 50.40"),
        ("1510", "ra BETWEEN 227.67 AND 227.72 AND dec BETWEEN -28.33 AND -28.29"),
    ]:
        query(
            "kspec_" + key,
            "koa",
            "SELECT koaid,object,targname,filehand,instrume,datlevel,filesize_mb,mjd,elaptime,slitname,specres,filter,progid FROM koa_nirspec WHERE koaimtyp='object' AND camera='spec' AND elaptime>40 AND "
            + sql,
        )


def hot():
    fields = "dp_id,target_name,t_min,em_min,em_max,snr,s_ra,s_dec,proposal_id,obs_title,obs_creator_did,obs_release_date"
    cond = "instrument_name='CRIRES' AND obs_collection='CRIRESplus' AND obs_release_date < '2026-12-24T00:00:00' AND em_min BETWEEN 1.465e-6 AND 1.472e-6 AND snr>90"
    query(
        "cd_hot",
        "eso",
        f"SELECT TOP 4000 {fields} FROM ivoa.ObsCore WHERE {cond} ORDER BY snr DESC",
    )


def night_products():
    for name in ("g196", "1510"):
        seen = set()
        for r in sorted(read("raw/kspec_" + name + ".csv"), key=lambda r: r["koaid"]):
            dt = r["koaid"][3:11]
            if name == "1510" and not ("2818B" in r["object"] or dt == "20160220"):
                continue
            if name == "g196" and (
                float(r["elaptime"]) < 200
                or r["filter"] != "NIRSPEC-3"
                or "primary" in r["object"]
                or dt < "2002"
            ):
                continue
            if dt in seen:
                continue
            seen.add(dt)
            url = (
                "https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-getL1list?instrument=NIRSPEC&koaid="
                + r["koaid"]
                + "&filehand="
                + r["filehand"]
            )
            query("k1_" + name + "_" + dt, "koa", url=url, ext="json")


def hot_controls():
    for tag, name in [("leo", "alf Leo"), ("beta", "bet Pic"), ("ori", "chi02 Ori")]:
        r = next(x for x in read("raw/cd_hot.csv") if x["target_name"] == name)
        query(
            "hband_" + tag,
            "eso",
            url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
            ext="fits",
        )


def koa_level1():
    # NIRSPEC-3 J spectra for G196-3 B, Keck K for 2M1510 B.
    # Paths use the first public product list in each night. The filehand's
    # volume for each individual exposure comes from that row's native metadata.
    for name in ("g196", "1510"):
        for r in sorted(read("raw/kspec_" + name + ".csv"), key=lambda r: r["koaid"]):
            dt = r["koaid"][3:11]
            if name == "1510" and "2818B" not in r["object"]:
                continue
            if name == "g196" and (
                float(r["elaptime"]) < 200
                or r["filter"] != "NIRSPEC-3"
                or "primary" in r["object"]
                or dt < "2002"
            ):
                continue
            ref = Path("raw") / f"k1_{name}_{dt}.json"
            if not ref.exists():
                continue
            info = json.loads(ref.read_text())
            listing = info.get("result", {})
            if not listing.get("data"):
                continue
            sub = next(u for u in listing["data"] if u["subdir"] == "ascii/flux")
            for fil in sorted(sub["lev1files"]):
                order = fil.split("_")[1]
                key = f"kr_{name}_" + dt + "_" + order + "_" + r["koaid"].split(".")[2]
                pre = r["filehand"].split("/lev0/")[0]
                filename = r["koaid"].split(".fits")[0] + "_" + order + "_flux.txt.gz"
                url = (
                    "https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-dnloadL1data?instrument=NIRSPEC&koaid="
                    + r["koaid"]
                    + "&filehand="
                    + pre
                    + "/lev1/ascii/flux/"
                    + filename
                )
                query(key, "koa", url=url, ext="gz")


def ground():
    cond = "ra BETWEEN 227.67 AND 227.72 AND dec BETWEEN -28.33 AND -28.29"
    query(
        "nirc2_1510",
        "koa",
        "SELECT koaid,object,targname,filehand,instrume,camname,rotposn,rotmode,parang,instangl,naxis1,naxis2,mjd_obs,elaptime,filter,progid FROM koa_nirc2 WHERE koaimtyp='object' AND "
        + cond,
    )
    query(
        "sofi_ref",
        "gaia",
        "SELECT source_id,ra,dec,ref_epoch,parallax,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<19 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',227.6987,-28.3051,0.084))",
        limit=20000,
    )
    for fn, inst, tag in [("001", "SOFI", "sofi"), ("004", "NAOS+CONICA", "naco")]:
        for row in read("raw/es_" + fn + "_science.csv"):
            if row["instrument"] != inst:
                continue
            dp = row["dp_id"]
            k = tag + "_" + dp[5:24].replace("-", "").replace(":", "")
            query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + dp, ext="fits")
            rec = json.loads((BASE / (k + ".json")).read_text())
            rec["path"] = "scratch/" + k + ".fits"
            (BASE / (k + ".json")).write_text(json.dumps(rec, indent=2) + "\n")


def nirc_ground():
    for r in read("raw/nirc2_1510.csv"):
        k = "ao_" + r["koaid"][3:17].replace(".", "_")
        url = (
            "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
            + r["filehand"]
        )
        query(k, "koa", url=url, ext="fits")
        a = BASE / (k + ".json")
        rec = json.loads(a.read_text())
        rec["path"] = "scratch/" + k + ".fits"
        a.write_text(json.dumps(rec, indent=2) + "\n")


def alground():
    q = "SELECT source_id,ra,dec,ref_epoch,parallax,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<20.8 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',81.4266,-74.4277,0.095))"
    query("al_ref", "gaia", q, limit=30000)
    r = json.loads(Path("raw/gem_005.json").read_text())[0]
    assert r["focal_plane_mask"] == "Imaging"
    query("gmos_2004", "gemini", url="https://archive.gemini.edu/file/" + r["name"], ext="fits")


def nirc_distortion():
    for dim in ["X", "Y", "Xerr_resid", "Yerr_resid"]:
        url = (
            "https://raw.githubusercontent.com/jluastro/nirc2_distortion/master/nirc2_distort_"
            + dim
            + "_post20150413_v1.fits"
        )
        query("dist_" + dim, "keck", url=url, ext="fits")


def old_crires():
    for r in read("raw/es_056_science.csv"):
        if r["instrument"] != "CRIRES":
            continue
        dp = r["dp_id"]
        k = "gcr_" + dp[6:25].replace("-", "").replace(":", "")
        query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + dp, ext="fits")
        a = BASE / (k + ".json")
        rec = json.loads(a.read_text())
        rec["path"] = "scratch/" + k + ".fits"
        a.write_text(json.dumps(rec, indent=2) + "\n")
    for key, ind, proj in [("gj1048", "056", "078.C-0025(A)"), ("eps", "009", "077.C-0449(A)")]:
        for r in read("raw/es_" + ind + "_reduced.csv"):
            if r["proposal_id"] == proj and "_RED" in r["obs_title"]:
                query(
                    "uvextra_" + key,
                    "eso",
                    url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
                    ext="fits",
                )


def skyserver():
    import math
    from urllib.parse import quote

    allrows = catalog()
    cones = {}
    for sid, r in allrows.items():
        ra, dec = float(r["ra"]), float(r["dec"])
        cos = math.cos(math.radians(dec))
        pmra = float(r["pmra"] or 0.0) / 3.6e6
        pmdec = float(r["pmdec"] or 0.0) / 3.6e6
        # Full sweep 1994-2027, with an extra 10" for targeting and catalog epochs.
        xx = ra - 7 * pmra / cos
        yy = dec - 7 * pmdec
        dx = (18 * abs(pmra) + 10.0 / 3600.0) / cos
        dy = 18 * abs(pmdec) + 10.0 / 3600.0
        assert xx - dx > 0.0 and xx + dx < 360.0
        cones[
            sid
        ] = f"(ra between {xx-dx:.6f} and {xx+dx:.6f} and dec between {yy-dy:.6f} and {yy+dy:.6f})"
    definitions = [
        (
            "sp19",
            "spAll",
            "spec_file,field,mjd,plug_ra,plug_dec,sdss_id,survey,class,subclass,z,z_err,zwarning,sn_median_i,sn_median_z,xcsao_rv,xcsao_erv",
        ),
        (
            "mwm",
            "mwm_boss_allvisit",
            "sdss_id,gaia_dr3_source_id,ra,dec,n_boss_visits,mjd,snr,zwarning_flags,xcsao_v_rad,xcsao_e_v_rad",
        ),
        (
            "spec",
            "SpecObjAll",
            "specObjID,plate,mjd,fiberID,ra,dec,instrument,survey,run2d,sciencePrimary,class,subclass,z,zErr,zWarning,snMedian,snMedian_i,snMedian_z,elodieZ,elodieZErr,elodieSpType",
        ),
        (
            "ap17",
            "apogeeVisit",
            "visit_id,apogee_id,[file],ra,dec,mjd,jd,telescope,snr,starflag,bc,vrel,vrelerr,vhelio,rv_chi2,xcorr_vrelerr,xcorr_vhelio",
        ),
        (
            "ap19",
            "apogee_drp_allvisit",
            "apogee_id,[file],fiberid,ra,dec,mjd,jd,telescope,sdss_id,gaia_release,snr,starflag,starflags,bc,vrel,vrelerr,vrad,xcorr_vrelerr,xcorr_vrad,n_components",
        ),
    ]
    for prefix, table, cols in definitions:
        for j, g in enumerate(chunks(list(cones), 12 if prefix == "sp19" else 14)):
            cond = " OR ".join(cones[k] for k in g)
            if prefix == "sp19":
                cond = cond.replace("ra between", "plug_ra between").replace(
                    "dec between", "plug_dec between"
                )
            sql = f"SELECT TOP 5000 {cols} FROM {table} WHERE {cond}"
            url = (
                "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch?cmd="
                + quote(sql)
                + "&format=csv"
            )
            key = f"sd_{prefix}_{j:02d}"
            query(key, "skyserver", url=url, group=g, limit=5000)
            p = BASE / (key + ".json")
            q = json.loads(p.read_text())
            q["sql"] = sql
            p.write_text(json.dumps(q, indent=2) + "\n")


def early_indi():
    for r in read("raw/es_009_science.csv"):
        if r["instrument"] != "CRIRES":
            continue
        dp = r["dp_id"]
        k = "ecr_" + dp[6:25].replace("-", "").replace(":", "")
        query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + dp, ext="fits")
        a = BASE / (k + ".json")
        rec = json.loads(a.read_text())
        rec["path"] = "scratch/" + k + ".fits"
        a.write_text(json.dumps(rec, indent=2) + "\n")


def west():
    sql = "select top 10 sas_url,specobjid,ra,dec from allspec where ra between 199.13 and 199.15 and dec between 57.590 and 57.604"
    from urllib.parse import quote

    query(
        "west_obs",
        "skyserver",
        url="https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch?cmd="
        + quote(sql)
        + "&format=csv",
    )
    for key, url in [
        ("legacy", "sdss/spectro/redux/26/spectra/lite/1319/spec-1319-52791-0524.fits"),
        ("boss", "eboss/spectro/redux/v5_13_2/spectra/lite/8200/spec-8200-58174-0098.fits"),
    ]:
        query("j1316_" + key, "sdss", url="https://dr17.sdss.org/sas/dr17/" + url, ext="fits")


def repeat_sdss():
    from collections import Counter
    from urllib.parse import quote

    cat = read("results/sdss.csv")
    spec = [
        r
        for r in cat
        if r["origin"] == "spec" and r["role"] == "search" and r["match"] == "isolated position"
    ]
    n = Counter(r["source_id"] for r in spec)
    ids = sorted([r["identifier"] for r in spec if n[r["source_id"]] > 1])
    sql = (
        "select top 100 sas_url,specobjid,ra,dec,mjd from allspec where specobjid in ("
        + ",".join(ids)
        + ")"
    )
    query(
        "repeat_urls",
        "skyserver",
        url="https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch?cmd="
        + quote(sql)
        + "&format=csv",
    )


def repeat_products():
    import csv

    with open("raw/repeat_urls.csv") as h:
        assert h.readline().strip() == "#Table1"
        for r in csv.DictReader(h):
            if r["specobjid"] in ("1485206059973896192", "9232406311282694144"):
                continue
            query(
                "repeat_" + r["specobjid"],
                "sdss",
                url=r["sas_url"].replace("data.sdss.org", "dr17.sdss.org"),
                ext="fits",
            )


def flatframes():
    for key, lo, hi in [("indi", 54014, 54019), ("aug", 55048, 55052), ("sept", 55074, 55091)]:
        cond = f"instrument='CRIRES' AND mjd_obs BETWEEN {lo} AND {hi} AND (dp_type LIKE '%FLAT%' OR dp_type LIKE '%WAVE%' OR dp_type LIKE '%LAMP%')"
        query(
            "nightflat_" + key,
            "eso",
            f"SELECT dp_id,dp_type,dp_tech,ins_mode,object,mjd_obs,filter_path,lambda_min,lambda_max,exposure,origfile,tpl_start,tpl_expno,ob_name FROM dbo.raw WHERE {cond} ORDER BY mjd_obs",
            limit=20000,
        )


def sdss_mirrors():
    import csv

    with open("raw/repeat_urls.csv") as h:
        next(h)
        for r in csv.DictReader(h):
            query("sas_" + r["specobjid"], "sdss", url=r["sas_url"], ext="fits")


def deepflat():
    for key, lo, hi in [("indi", 53980, 54060), ("gj", 55042, 55094)]:
        fields = "dp_id,dp_type,dp_tech,object,mjd_obs,filter_path,lambda_min,lambda_max,exposure,det_dit,det_ndit,origfile,tpl_start,tpl_expno,ob_name"
        cond = f"instrument='CRIRES' AND mjd_obs BETWEEN {lo} AND {hi} AND dp_type='FLAT' AND (det_ndit>10 OR (mjd_obs BETWEEN 54010 AND 54026))"
        query(
            "deepflat_" + key,
            "eso",
            f"SELECT {fields} FROM dbo.raw WHERE {cond} ORDER BY mjd_obs",
            limit=10000,
        )


def oldstd():
    for key, lo, hi in [("indi", 54014, 54020), ("gj", 55048, 55090)]:
        cols = "dp_id,object,ob_name,prog_id,mjd_obs,exposure,det_ndit,dp_type,dp_tech,ins_mode,origfile,filter_path,tel_airm_start"
        cond = f"instrument='CRIRES' AND dp_cat='CALIB' AND dp_type='STD' AND mjd_obs BETWEEN {lo} AND {hi}"
        query(
            "oldstd_" + key,
            "eso",
            f"SELECT {cols} FROM dbo.raw WHERE {cond} ORDER BY mjd_obs",
            limit=20000,
        )


def models():
    base = "https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=bt-settl-cifist"
    query("svo_catalog", "svo", url=base + "&teff=1300&logg=5.0", ext="xml")
    import re

    text = Path("raw/svo_catalog.xml").read_text()
    for temp in (1300, 2200, 1200, 2400):
        line = next(line for line in text.splitlines() if f"teff:{temp}, logg:5, meta:0" in line)
        ref = re.search(r"CDATA\[(https:.*?)\]\]", line).group(1)
        key = f"model_{temp}"
        query(key, "svo", url=ref + "&format=ascii", ext="txt")
        p = BASE / (key + ".json")
        q = json.loads(p.read_text())
        q["path"] = "scratch/" + key + ".txt"
        p.write_text(json.dumps(q, indent=2) + "\n")


def repeat_full():
    import csv

    with open("raw/repeat_urls.csv") as h:
        next(h)
        for r in csv.DictReader(h):
            if r["specobjid"][:4] in ("1485", "5841", "5849"):
                query(
                    "spfull_" + r["specobjid"],
                    "sdss",
                    url=r["sas_url"]
                    .replace("data.sdss.org", "dr17.sdss.org")
                    .replace("/lite/", "/full/"),
                    ext="fits",
                )


def luhman_old():
    from itertools import groupby

    rr = sorted(
        [
            r
            for r in read("raw/es_007_science.csv")
            if r["instrument"] == "CRIRES" and r["filter_path"] == "Ks"
        ],
        key=lambda r: r["mjd_obs"],
    )
    for (nt, ob), group in groupby(rr, key=lambda r: (int(float(r["mjd_obs"]) + 0.5), r["ob_id"])):
        items = list(group)
        for i, r in enumerate(items):
            key = f"lcr_{nt}_{ob}_{i:02d}"
            query(
                key,
                "eso",
                url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
                ext="fits",
            )
            p = BASE / (key + ".json")
            q = json.loads(p.read_text())
            q.update(path="scratch/" + key + ".fits", dp_id=r["dp_id"], ob=ob, index=i, night=nt)
            p.write_text(json.dumps(q, indent=2) + "\n")


def legacy_plate():
    key = "legacy13_"
    for name, url in [
        (
            "dr17",
            "https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/1319/spec-1319-52791-0524.fits",
        ),
        ("dr7", "https://das.sdss.org/spectro/1d_26/1319/1d/spSpec-52791-1319-524.fit"),
        (
            "dr12",
            "https://data.sdss.org/sas/dr12/sdss/spectro/redux/26/spectra/1319/spec-1319-52791-0524.fits",
        ),
        (
            "dr17lite",
            "https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/lite/1319/spec-1319-52791-0524.fits?download=1",
        ),
    ]:
        query(key + name, "sdss", url=url, ext="fits")


def ao_g196():
    cond = "ra BETWEEN 151.066 AND 151.100 AND dec BETWEEN 50.36 AND 50.40"
    query(
        "nirc2_g196",
        "koa",
        "SELECT koaid,object,targname,filehand,instrume,camname,rotposn,rotmode,parang,instangl,naxis1,naxis2,mjd_obs,elaptime,filter,progid FROM koa_nirc2 WHERE koaimtyp='object' AND "
        + cond,
    )


def more_crires():
    for key, number in [("sips", "091"), ("delorme", "050")]:
        for r in read("raw/es_" + number + "_reduced.csv"):
            if r["instrument_name"] != "CRIRES" or r["obs_release_date"][:10] > "2026-12-24":
                continue
            dp = r["dp_id"]
            k = (
                key
                + "_"
                + r["obs_creator_did"].split("_")[-2]
                + "_"
                + str(int(float(r["t_min"])))
                + "_"
                + dp[-3:]
            )
            query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + dp, ext="fits")
            p = BASE / (k + ".json")
            q = json.loads(p.read_text())
            q.update(path="scratch/" + k + ".fits", dp_id=dp)
            p.write_text(json.dumps(q, indent=2) + "\n")


def g196_narrow():
    for r in read("raw/nirc2_g196.csv"):
        if r["object"] != "G196-3B":
            continue
        k = "g196ao_" + r["koaid"][3:17].replace(".", "_")
        url = (
            "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
            + r["filehand"]
        )
        query(k, "koa", url=url, ext="fits")
        a = BASE / (k + ".json")
        rec = json.loads(a.read_text())
        rec.update(path="scratch/" + k + ".fits", koaid=r["koaid"])
        a.write_text(json.dumps(rec, indent=2) + "\n")


def plate1319():
    key = "specPlate_1319"
    url = "https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/1319/spPlate-1319-52791.fits"
    query(key, "sdss", url=url, ext="fits")
    p = BASE / (key + ".json")
    x = json.loads(p.read_text())
    x["path"] = "scratch/" + key + ".fits"
    p.write_text(json.dumps(x, indent=2) + "\n")


def raw_pair():
    from astropy.io import fits

    for r in read("input/cr_pairs.csv"):
        if r["system"] != "sips" and r["key"] not in [
            "delorme_J1228_60548_263",
            "delorme_Y1029_60547_137",
        ]:
            continue
        h = fits.getheader("scratch/" + r["key"] + ".fits")
        orig = sorted({h[k].split(".fits")[0] for k in h if k.startswith("PROV")})
        for i, dp in enumerate(orig if r["system"] == "sips" else orig[:2]):
            k = "rawpair_" + r["key"] + "_" + str(i)
            query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + dp, ext="fits")
            a = BASE / (k + ".json")
            rec = json.loads(a.read_text())
            rec.update(path="scratch/" + k + ".fits", dp_id=dp, product=r["key"])
            a.write_text(json.dumps(rec, indent=2) + "\n")


def virac_meta():
    query(
        "virac_tables",
        "esoCat",
        "SELECT table_name,description FROM tap_schema.tables WHERE table_name LIKE '%virac%' OR table_name LIKE '%vvv%' OR table_name LIKE '%vhs%'",
    )
    query(
        "virac_fields",
        "esoCat",
        "SELECT table_name,column_name,description FROM tap_schema.columns WHERE table_name LIKE '%virac%' OR table_name LIKE 'vvv%ts%' ORDER BY table_name",
    )


def more_catalogues():
    query("vista_tables", "esoCat", "SELECT table_name FROM TAP_SCHEMA.tables", limit=4000)
    query(
        "vista_columns",
        "esoCat",
        "SELECT table_name,column_name,description FROM TAP_SCHEMA.columns WHERE table_name LIKE '%VIRAC%' OR table_name LIKE '%VHS%' ORDER BY table_name",
        limit=5000,
    )


def virac_target():
    x = 261.66955
    y = -22.63145
    for tab, tag in [("SOURCES", "core"), ("REJECTED_SOURCES", "reject")]:
        cond = f"1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{x},{y},0.01667))"
        query(
            "v1726_" + tag,
            "esoCat",
            "SELECT * FROM safcat.VVVX_VIRAC_V2_" + tab + " WHERE " + cond,
            limit=5000,
        )


def infrared():
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    from inventory import FOCUS

    cat = catalog()
    t = [r for r in cat.values() if r["role"] in ["search", "benchmark"]]
    z = SkyCoord([float(r["ra"]) for r in t] * u.deg, [float(r["dec"]) for r in t] * u.deg).galactic
    ids = [
        r["source_id"]
        for r, l, b in zip(t, z.l.wrap_at(180 * u.deg).deg, z.b.deg)
        if -100 < l < 20 and abs(b) < 12
    ]
    allids = list(dict.fromkeys(ids + [i for x in ids for i in cat[x]["links"].split("|") if i]))
    for j, g in enumerate(chunks(allids, 8)):
        pred = " OR ".join(
            f"1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{float(cat[s]['ra']):.7f},{float(cat[s]['dec']):.7f},0.00555556))"
            for s in g
        )
        for kind in ["SOURCES", "REJECTED_SOURCES"]:
            query(
                f"vir2_{kind}_{j}",
                "esoCat",
                "SELECT * FROM safcat.VVVX_VIRAC_V2_" + kind + " WHERE " + pred,
                limit=15000,
                group=g,
            )
    for j, s in enumerate(FOCUS):
        fields = "dp_id,instrument_name,dataproduct_type,obs_collection,proposal_id,obs_title,target_name,t_min,t_exptime,s_ra,s_dec,s_fov,s_resolution,s_pixel_scale,filter,obs_release_date"
        pred = f"1=CONTAINS(POINT('ICRS',{cat[s]['ra']},{cat[s]['dec']}),s_region) AND dataproduct_type IN ('image','measurements')"
        query(
            f"widefield_{j}",
            "eso",
            "SELECT " + fields + " FROM ivoa.ObsCore WHERE " + pred,
            limit=40000,
            group=[s],
        )


def southern_red():
    """Red-arm time series of two late-type companion systems and one control."""
    for i, tag in [(95, "koe"), (23, "den"), (91, "sips")]:
        data = sorted(read("raw/es_%03d_reduced.csv" % i), key=lambda r: r["t_min"])
        for j, r in enumerate(data):
            if r["instrument_name"] != "UVES" or "RED" not in r["obs_title"]:
                continue
            key = "multiuv_" + tag + "_%02d" % j
            query(
                key,
                "eso",
                url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
                ext="fits",
            )


def j0219():
    data = sorted(read("raw/es_010_reduced.csv"), key=lambda r: r["t_min"])
    for r in data:
        if r["instrument_name"] == "CRIRES":
            query(
                "j0219_" + str(int(float(r["t_min"]))),
                "eso",
                url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
                ext="fits",
            )


def hires_koe():
    q = "SELECT koaid, object, filehand, mjd, elaptime, slitname, specres, progid FROM koa_hires WHERE koaid='HI.19980920.35868.fits'"
    query("hired_koe", "koa", q)
    f = Path("raw/hired_koe.csv")
    if not f.exists():
        return
    r = read(f)[0]
    base = "https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-getL1list?instrument=HIRES&koaid="
    query("hirelist_koe", "koa", url=base + r["koaid"] + "&filehand=" + r["filehand"], ext="json")


def hires_products():
    r = read("raw/hired_koe.csv")[0]
    listing = json.loads(Path("raw/hirelist_koe.json").read_text())["result"]
    for row in listing["data"]:
        for file in row["lev1files"]:
            if not ("caliblist" in file or "_qa" in file):
                continue
            url = (
                "https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-dnloadL1data?instrument=HIRES&koaid="
                + r["koaid"]
                + "&filehand="
                + listing["lev1subdir_prefix"]
                + "/"
                + row["subdir"]
                + "/"
                + file
            )
            query(
                "hires_" + ("caliblist" if "caliblist" in file else "qa"),
                "koa",
                url=url,
                ext=file.split(".")[-1],
            )
    q = "SELECT koaid,koaimtyp,ra,dec,object,targname,filehand,mjd,elaptime,slitname,specres,progid FROM koa_hires WHERE mjd BETWEEN 51075.98 AND 51076.85 ORDER BY mjd"
    query("hires_night", "koa", q)
    query(
        "hires_target",
        "koa",
        url="https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
        + r["filehand"],
        ext="fits",
    )


def hires_more():
    for a in read("raw/hires_night.csv"):
        k = a["koaid"][12:17]
        if k in [
            "05626",
            "05887",
            "06039",
            "06203",
            "24780",
            "25257",
            "26256",
            "31811",
            "52001",
            "53084",
        ]:
            url = (
                "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
                + a["filehand"]
            )
            query("hires_" + k, "koa", url=url, ext="fits")


def thar():
    query(
        "thar_uves",
        "eso",
        url="https://www.eso.org/sci/facilities/paranal/instruments/uves/tools/tharatlas/thar_uves.dat",
        ext="dat",
    )


def j0219_raw():
    """Find the first opposite nods of the K2166 sequence on each night."""
    from astropy.io import fits

    for p in sorted(Path("raw").glob("j0219_*.fits")):
        h = fits.getheader(p)
        for j in range(1, 1 + int(h["NCOMBINE"]) if "NCOMBINE" in h else 75):
            if "PROV" + str(j) not in h:
                break
            code = h["PROV" + str(j)].split(".fits")[0]
            if not code.startswith("CRIRE."):
                continue
            k = "jp_" + p.stem.split("_")[-1] + "_%02d" % j
            query(k, "eso", url="https://dataportal.eso.org/dataPortal/file/" + code, ext="fits")
            f = BASE / (k + ".json")
            m = json.loads(f.read_text())
            m.update(path="scratch/" + k + ".fits", dp_id=code)
            f.write_text(json.dumps(m, indent=2) + "\n")


def hires_g196():
    for d1, d2 in [(50957, 50958), (50958, 50959), (51338, 51339)]:
        query(
            f"ghnight_{d1}",
            "koa",
            f"SELECT koaid,koaimtyp,ra,dec,object,targname,filehand,mjd,elaptime,slitname,specres,progid FROM koa_hires WHERE mjd BETWEEN {d1} AND {d2} ORDER BY mjd",
        )


def hires_frame(key, entry):
    url = (
        "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
        + entry["filehand"]
    )
    query(key, "koa", url=url, ext="fits")


def g196_frames():
    frames = {
        50957: "11600 11763 11859 19817 20055 20909",
        50958: "19573 19652 19737 22381",
        51338: "10648 10799 16799 20654 21137",
    }
    for day, ids in frames.items():
        for row in read("raw/ghnight_" + str(day) + ".csv"):
            tag = row["koaid"][12:17]
            if tag in ids.split():
                hires_frame(f"gh_{day}_{tag}", row)


def indi_primary():
    ids = ["6412595290592307840", "6412596012147286784", "6412596012148550528"]
    query(
        "india_gaia",
        "gaia",
        url="https://gea.esac.esa.int/data-server/data?ID="
        + ids[0]
        + "&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA",
    )
    query(
        "india_cat",
        "gaia",
        "SELECT * FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(ids) + ")",
    )
    query(
        "india_tables",
        "gaia",
        "SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'gaiadr4.%'",
    )
