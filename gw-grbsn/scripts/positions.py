"""Compare reported afterglow positions to cone centres and Gaia matches."""
from math import asin, cos, degrees, radians, sin, sqrt


def sexagesimal(text):
    d, m, s = map(float, text.lstrip("+-").split(":"))
    return (-1 if text.startswith("-") else 1) * (d + m/60 + s/3600)


def separation(ra1, dec1, ra2, dec2):
    a, b, c, d = map(radians, (ra1, dec1, ra2, dec2))
    h = sin((d-b)/2)**2 + cos(b)*cos(d)*sin((c-a)/2)**2
    return 7200 * degrees(asin(min(1, sqrt(h))))


def compare_positions(catalog, summary, positions):
    checks = []
    for pos in positions:
        tid = pos["target_id"]
        t, match = catalog[tid], summary[tid]
        ra = 15 * sexagesimal(pos["ra_hms"])
        dec = sexagesimal(pos["dec_dms"])
        offset = separation(ra, dec, float(t["ra_deg"]), float(t["dec_deg"]))
        lo = hi = direct = None
        if match["gaia_source_id"]:
            dist = float(match["sep_arcsec"])
            # Legacy snapshot supplies only the radius, rounded to 0.0001 arcsec.
            lo = max(0, abs(dist-offset)-.00005)
            hi = dist + offset + .00005
            if match.get("gaia_ra_deg") and match.get("gaia_dec_deg"):
                direct = separation(ra, dec, float(match["gaia_ra_deg"]), float(match["gaia_dec_deg"]))
        checks.append(dict(target_id=tid, source_id=match["gaia_source_id"],
                           instrument=pos["instrument"], center_offset_arcsec=offset,
                           gaia_min_arcsec=lo, gaia_max_arcsec=hi, gaia_direct_arcsec=direct))
    return checks
