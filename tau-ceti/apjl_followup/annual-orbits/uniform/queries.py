"""Write the ADQL and ESA TAP URLs. No network access."""
from pathlib import Path
from urllib.parse import urlencode
import json

HOME = Path(__file__).resolve().parent
BASE = "https://gea.esac.esa.int/tap-server/tap/sync?"
REQ = "https://gea.esac.esa.int/data-server/data?"


def url(q):
    return BASE + urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=100000, QUERY=q)
    )


def epoch(ids):
    return REQ + urlencode(
        dict(
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            RETRIEVAL_TYPE="EPOCH_ASTROMETRY",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
        )
    )


def make():
    qs = {
        "bright_index.csv": "SELECT source_id,random_index,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<6"
    }
    for run in ("main", "supp"):
        nss = "gaiadr4.nss_two_body_orbit" + ("_supp" if run == "supp" else "")
        qs["orbits_" + run + ".csv"] = (
            "SELECT o.source_id,g.random_index,g.phot_g_mean_mag,g.parallax,g.radial_velocity,g.bp_rp,g.ecl_lat,f.has_epoch_astrometry FROM "
            + nss
            + " AS o JOIN gaiadr4.gaia_source AS g ON o.source_id=g.source_id JOIN gaiadr4.all_source_flags AS f ON f.source_id=g.source_id WHERE o.solution_type='OrbitalAlternative' AND o.period>=210 AND o.period<510"
        )
    qs[
        "field_18.csv"
    ] = "SELECT TOP 224 g.source_id,g.random_index,g.phot_g_mean_mag,g.bp_rp,g.ecl_lat,g.ecl_lon,g.parallax,g.radial_velocity,g.ruwe,g.astrometric_n_good_obs_al,f.has_epoch_astrometry FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE g.random_index<500 AND g.phot_g_mean_mag>=18 AND f.has_epoch_astrometry='true' ORDER BY g.random_index"
    return qs


if __name__ == "__main__":
    qs = make()
    print("\n\n".join("-- " + k + "\n" + v for k, v in qs.items()))
