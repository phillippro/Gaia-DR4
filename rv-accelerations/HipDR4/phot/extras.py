from stars import *

x = pd.read_csv("../parent.csv")
xp = "mass_flame,mass_flame_lower,mass_flame_upper,evolstage_flame,flags_flame,lum_flame,radius_flame,mass_gspphot,mass_gspphot_lower,mass_gspphot_upper,teff_gspphot,logg_gspphot,mh_gspphot"
sp = "mass_flame_spec,mass_flame_spec_lower,mass_flame_spec_upper,evolstage_flame_spec,flags_flame_spec,lum_flame_spec,radius_flame_spec,teff_gspspec_calib,logg_gspspec_calib,mh_gspspec_calib"
sel = lambda f, fields: ",".join(f + "." + w for w in fields.split(","))
templates = {
    "stellar": f"select g.source_id,{sel('x',xp)},{sel('s',sp)} from gaiadr4.gaia_source as g left outer join gaiadr4.ap_xp as x on g.source_id=x.source_id left outer join gaiadr4.ap_rvs as s on g.source_id=s.source_id where g.source_id in (IDS)",
    "multi": "select source_id,number_of_pairs,related_sources from gaiadr4.nss_multiplicity where source_id in (IDS)",
}


def attempt(k, retry=1):
    n, v, Q = k
    f = Path(n + ".csv")
    f.parent.mkdir(exist_ok=True)
    if f.exists():
        return pd.read_csv(f)
    q = Q.replace("IDS", ",".join(map(str, v)))
    for i in range(retry):
        t0 = time.time()
        try:
            d = {
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "MAXREC": 300000,
                "QUERY": q,
            }
            r = requests.post(END, data=d, timeout=100)
            if not r.ok or r.content.startswith(b"<"):
                raise ValueError((r.status_code, r.text[:1000]))
            y = pd.read_csv(io.BytesIO(r.content))
            assert len(y) < 300000
            if "g.source_id" in q:
                assert set(y.source_id) == set(v), (len(y), len(v))
            f.with_suffix(".json").write_text(
                json.dumps(dict(q=q, n=len(y), sha256=hashlib.sha256(r.content).hexdigest()))
            )
            f.write_bytes(r.content)
            print(n, len(y), len(v), round(time.time() - t0, 2), flush=True)
            return y
        except Exception as e:
            print(n, e, flush=True)
            time.sleep(1 + i)
    return None
