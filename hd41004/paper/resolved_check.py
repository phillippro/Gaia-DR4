"""Check the secondary tracks against the public HRCam compilation.

Only the projected relative motion is replaced in the sensitivity test.
The G contrast remains unchanged. A catalogue and a speckle contrast are
not interchangeable when the passbands differ.
"""
import tarfile
import numpy as np
from observations import INPUT, OUT, CACHE, read, b
from pair_transfer import catalogue, load_pairs, windows, reduce_star
from peak_test import compute

NAMES = {
    "05565-7017": "HIP 28115",
    "06497-7433": "HIP 32735",
    "05163-5117": "HIP 24572",
    "04038-4429": "HIP 18958",
    "08111-5455": "HIP 40069",
    "07339-4644": "HIP 36781",
}


def matches():
    """First match all 21 comparison stars by coordinates. Check identities."""
    lines = []
    coords = []
    with tarfile.open(INPUT / "soar_all.tar.gz", "r:gz") as z:
        tab = z.getmember("datdouble.txt")
        if not tab.isfile() or tab.size > 25000000:
            raise ValueError("unexpected SOAR table")
        with z.extractfile(tab) as f:
            for line in f:
                s = line.decode("ascii", errors="replace")
                ra, dec = map(float, s[44:64].split())
                lines.append(s)
                coords.append([ra, dec])
    ra, dec = np.asarray(coords).T
    rows = []
    summary = []
    for label, prefix in (("south", ""), ("north", "north_")):
        primaries, _ = catalogue(prefix)
        for j, r in enumerate(read(prefix + "pair_selection.tsv"), 1):
            i = r["primary_id"]
            p = primaries[i]
            cn = np.cos(np.radians(float(p["dec"])))
            x = float(p["ra"]) - float(p["pmra"]) * 17.5 / (3.6e6 * cn)
            y = float(p["dec"]) - float(p["pmdec"]) * 17.5 / 3.6e6
            offset = np.hypot(((ra - x + 180) % 360 - 180) * cn, dec - y) * 3600
            found = np.flatnonzero(offset < 5.0)
            info = dict(sample=label, rank=j, primary_id=i)
            wds = {lines[k][:10] for k in found}
            if len(wds) > 1:
                raise ValueError("ambiguous SOAR identity")
            yrs = []
            for k in found:
                s = lines[k]
                fields = s[64:].split()
                if s[28:44].strip() != NAMES[s[:10]]:
                    raise ValueError("SOAR name mismatch")
                yr = float(fields[0])
                rho = float(fields[5]) * 1000
                theta = np.deg2rad(float(fields[3]))
                east, north = rho * np.array([np.sin(theta), np.cos(theta)])
                de = east - float(r["east_mas"]) - (yr - 2017.5) * float(r["east_rate"])
                dn = north - float(r["north_mas"]) - (yr - 2017.5) * float(r["north_rate"])
                yrs.append(yr)
                rows.append(
                    dict(
                        **info,
                        wds=s[:10],
                        hip=s[28:44].strip(),
                        pair=s[10:28].strip(),
                        offset_arcsec=offset[k],
                        year=yr,
                        band=fields[1],
                        pa_deg=float(fields[3]),
                        sep_mas=rho,
                        flag=fields[8],
                        east_mas=east,
                        north_mas=north,
                        difference_east=de,
                        difference_north=dn,
                        vector_error_mas=np.hypot(de, dn)
                    )
                )
            bracket = bool(yrs and min(yrs) < 2017.5 < max(yrs))
            summary.append(
                dict(
                    **info,
                    wds=next(iter(wds), ""),
                    measurements=len(yrs),
                    epochs=len(set(yrs)),
                    first=min(yrs) if yrs else "",
                    last=max(yrs) if yrs else "",
                    bracket=int(bracket)
                )
            )
    if {r["wds"] for r in rows} != set(NAMES):
        raise ValueError("verify SOAR selection")
    return rows, summary


def track(rows):
    """Use only the speckle vectors, with one average per epoch."""
    t = np.array([float(r["year"]) for r in rows])
    sky = np.array([[float(r[k]) for k in ("east_mas", "north_mas")] for r in rows])
    yr = np.unique(t)
    z = np.stack([np.mean(sky[t == u], axis=0) for u in yr])
    A = np.c_[np.ones_like(yr), yr - 2017.5]
    pos, rate = np.linalg.lstsq(A, z, rcond=None)[0]
    return dict(east_mas=pos[0], north_mas=pos[1], east_rate=rate[0], north_rate=rate[1])


def run():
    rows, screen = matches()
    b.write_table(OUT / "resolved_pairs.tsv", rows)
    b.write_table(OUT / "resolved_screening.tsv", screen)
    cat, _ = catalogue()
    pairs = read("pair_selection.tsv")
    if any(r["sample"] == "north" and r["bracket"] for r in screen):
        raise ValueError("unexpected northern SOAR coverage")
    selected = {r["primary_id"] for r in screen if r["bracket"]}
    print("matched", len(rows), "measurements", len(selected), "bracketing pairs", flush=True)
    data = load_pairs(pairs)
    template = dict(np.load(CACHE / "templates.npz"))
    flags = read("peak_flags.tsv")
    old = {r["primary_id"]: r for r in read("peak_results.tsv")}
    out = []
    trans = []
    for r in pairs:
        i = r["primary_id"]
        if i not in selected:
            continue
        geometry = track([a for a in rows if a["primary_id"] == i])
        pair = dict(primary_id=i, q=float(r["q"]), **geometry)
        w, inf = windows(i, cat[i], data)
        visits, _ = reduce_star(w, pair, template, inf)
        fl = [a for a in flags if a["primary_id"] == i]
        z = compute(visits, fl, pair)
        x = old[i]
        np.testing.assert_allclose(z["released"], float(x["released"]), atol=1e-8)
        trans.extend(visits)
        tab = dict(
            primary_id=i,
            rank=x["rank"],
            **geometry,
            transits=len(visits),
            released=z["released"],
            catalogue_all=float(x["images"]),
            speckle_all=z["images"],
            catalogue_flag=float(x["flag_rule"]),
            speckle_flag=z["flag_rule"],
            speckle_separation=z["separation"]
        )
        out.append(tab)
        print(tab, flush=True)
    b.write_table(OUT / "resolved_transits.tsv", trans)
    b.write_table(OUT / "resolved_check.tsv", out)


if __name__ == "__main__":
    run()
