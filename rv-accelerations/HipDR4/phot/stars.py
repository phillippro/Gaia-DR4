import pandas as pd, io, requests, hashlib, json, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor as Pool

END = "https://gea.esac.esa.int/tap-server/tap/sync"
cols = "source_id,phot_g_mean_mag,bp_rp,ra,dec,pmra,pmdec,parallax,parallax_error,ruwe,astrometry_origin,unreliable_astrometry,unreliable_g_photometry,tentative_parallax_bias,blended,rv_used_in_astrometry,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,ipd_frac_odd_win,ipd_frac_high_gof,phot_bp_mean_mag,phot_rp_mean_mag,phot_g_mean_flux_over_error,phot_bp_mean_flux_over_error,phot_rp_mean_flux_over_error,rv_assumed_sb2,fraction_double_lined,fraction_emission_lines,radial_velocity,radial_velocity_error,radial_velocity_origin,rv_nb_transits,rv_renormalised_gof,has_systemic_rv,vbroad,vbroad_error,phot_variable_flag,phot_variable_best_class,ap_origin,teff,logg,mh,extinction_origin,ag,ebpminrp,l,b"


def read(q, n=20000, method="post"):
    d = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": n, "QUERY": q}
    if method == "get":
        r = requests.get(END, params=d, timeout=75)
    else:
        r = requests.post(END, data=d, timeout=75)
    if not r.ok:
        raise ValueError((r.status_code, r.text[:320]))
    if r.content.startswith(b"<"):
        raise ValueError(r.text[:260])
    return pd.read_csv(io.BytesIO(r.content)), hashlib.sha256(r.content).hexdigest()


def chunk(k):
    n, v = k
    dest = Path("cache") / (f"s{n:03d}.csv")
    if dest.exists():
        return pd.read_csv(dest)
    ids = ",".join(map(str, v))
    q = f"select {cols} from gaiadr4.gaia_source where source_id in ({ids})"
    for i in range(5):
        try:
            t0 = time.time()
            d, h = read(q, method="post" if i == 0 else "get")
            assert len(d) == len(v) and set(d.source_id) == set(v)
            dest.with_suffix(".json").write_text(json.dumps(dict(sha=h, query=q, n=len(d))))
            d.to_csv(dest, index=False)
            print(n, len(d), time.time() - t0, flush=True)
            return d
        except Exception as e:
            print(n, e, flush=True)
            time.sleep(2 + i)
    raise ValueError(n)


if __name__ == "__main__":
    Path("cache").mkdir(exist_ok=True)
    x = pd.read_csv("../parent.csv")
    jobs = [(i // 270, x.source_id.iloc[i : i + 270].tolist()) for i in range(0, len(x), 270)]
    with Pool(5) as p:
        y = pd.concat(list(p.map(chunk, jobs)))
    assert len(y) == 10307 and y.source_id.is_unique
    y = y.sort_values("source_id")
    y.to_csv("stars.csv", index=False)
    print(y.isna().sum(), y.head())
