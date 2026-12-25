"""Match the EDR3 HGCA to DR4 and reduce both missions' observing geometry for a baseline test."""
import argparse
from hashlib import sha256
from pathlib import Path
import gzip
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from audit import INPUT, require
from dr4_epochs import DIRECT
from orbit_integrals import stars
from volume import VOLUME

BASE = INPUT / "baseline"
HGCA_URL = "https://raw.githubusercontent.com/t-brandt/orvara/764dae85c90c030431ebf5c722ce32e3729b28ba/HGCA_vEDR3.fits"
HGCA_HASH = "23684d583baaa236775108b360c650e79770a695e16914b1201f290c1826065c"
SETS = [(DIRECT, "target"), (DIRECT, "edge"), (DIRECT, "wide"), (VOLUME, "surveyextra")]
RAD = 180.0 * 3600.0 / np.pi


def unit(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)), axis=1)


def velocity_position(g):
    ra = (
        g.gaia_ra
        + (2017.5 - g.epoch_ra_gaia) * g.pmra_gaia / np.cos(np.deg2rad(g.gaia_dec)) / 3600000.0
    )
    dec = g.gaia_dec + (2017.5 - g.epoch_dec_gaia) * g.pmdec_gaia / 3600000.0
    return unit(ra, dec)


def match(fits_file):
    from astropy.io import fits

    require(sha256(fits_file.read_bytes()).hexdigest() == HGCA_HASH, "Check HGCA input")
    a = fits.getdata(fits_file, 1)
    g = pd.DataFrame(
        {
            key: np.asarray(a[key], dtype=np.int64 if key.endswith("id") else float)
            for key in a.dtype.names
            if key != "radial_velocity_source"
        }
    )
    require(len(g) == 115346 and g.hip_id.is_unique, "HGCA changed")
    x = pd.concat(
        [
            pd.read_csv(
                base / (name + "_source.csv.gz"),
                float_precision="round_trip",
                index_col="source_id",
            ).assign(archive=name)
            for base, name in SETS
        ]
    )
    h = stars().join(x[["ra", "dec", "archive", "phot_g_mean_mag"]])
    require(h.ra.notna().all() and h.index.is_unique, "Missing epoch sources")
    sep, ix = cKDTree(velocity_position(g)).query(unit(h.ra, h.dec), k=2)
    v = h.join(g.iloc[ix[:, 0]].set_index(h.index))
    v["sep_arcsec"] = sep[:, 0] * RAD
    v["second_arcsec"] = sep[:, 1] * RAD
    close = v.sep_arcsec.lt(1.0)
    require(np.array_equal(close, h.index.isin(g.gaia_source_id)), "Position and ID differ")
    d = v[close].copy()
    require(
        len(d) == 57
        and d.hip_id.nunique() == len(d)
        and d.target.count() == 35
        and d.survey.count() == 46
        and d.second_arcsec.min() > 10.0
        and d.sep_arcsec.max() < 0.01,
        "Unexpected Hipparcos overlap",
    )
    np.testing.assert_array_equal(d.gaia_source_id, d.index)
    return d


def reference_points(raw, name, ids):
    # Read the actual tangent-plane origins. Check every transit, including discarded ones.
    folders = [raw / name]
    paths = [p for folder in folders for p in folder.glob("delivery*.vot")]
    if not paths:
        paths = list((raw / name).glob("delivery*.vot.gz"))
    require(paths, "No raw Gaia files for " + name)
    data = {}
    for f in paths:
        with (gzip.open(f, "rb") if f.suffix == ".gz" else f.open("rb")) as v:
            keys = []
            for _, el in ET.iterparse(v, events=("end",)):
                tag = el.tag.split("}")[-1]
                if tag == "FIELD":
                    keys.append(el.get("name"))
                elif tag == "TR":
                    sid = int(el[keys.index("source_id")].text)
                    if sid in ids:
                        p = tuple(float(el[keys.index(col)].text) for col in ("ra0", "dec0"))
                        if p != data.setdefault(sid, p):
                            raise ValueError("Changing origin for " + str(sid))
                    el.clear()
    require(set(data) == ids, "Missing coordinates in " + name)
    return pd.DataFrame.from_dict(data, orient="index", columns=["ra0", "dec0"])


def hip_schedule(hip, folder):
    label = f"{hip:06d}"
    p = folder / ("H" + label[:3]) / ("HIP" + label + ".d")
    header = p.read_text().splitlines()[0].split()
    x = np.loadtxt(p, skiprows=1)
    require(x.shape == (int(header[2]), 7) and int(header[0]) == hip, "Wrong Hipparcos file")
    # Public DVD IAD supply the observing window. Do not add the abscissa residuals
    # as another datum since they contributed to the calibrated HGCA.
    q = pd.DataFrame(x[:, [1, 2, 3, 4, 6]], columns=["epoch", "pf", "cpsi", "spsi", "sres"])
    require(q.sres.gt(0).all(), "Check rejected Hipparcos scans")
    np.testing.assert_allclose(np.hypot(q.cpsi, q.spsi), 1.0, atol=8.0e-5)
    q.insert(0, "hip_id", hip)
    return (
        q,
        dict(
            hip_id=hip,
            format_solution=int(header[4]),
            hip_scans=len(q),
            file_sha256=sha256(p.read_bytes()).hexdigest(),
        ),
    )


def prepare(hgca, hip, raw, folder):
    d = match(hgca)
    refs = pd.concat(
        [reference_points(raw, archive, set(z.index)) for archive, z in d.groupby("archive")]
    )
    d = d.join(refs)
    print(
        "Maximum coordinate differences in mas",
        np.max(abs(d[["ra", "dec"]].values - d[["ra0", "dec0"]].values), axis=0) * 3600000.0,
        flush=True,
    )
    schedules, manifest = zip(*(hip_schedule(k, hip) for k in d.hip_id))
    d = d.merge(
        pd.DataFrame(manifest).set_index("hip_id"),
        left_on="hip_id",
        right_index=True,
        validate="one_to_one",
    )
    folder.mkdir(parents=True, exist_ok=True)
    d.to_csv(folder / "matches.tsv", sep="\t", index_label="source_id")
    pd.concat(schedules, ignore_index=True).to_csv(folder / "hip.tsv", sep="\t", index=False)
    print(len(d), d.target.count(), d.survey.count(), int(d.hip_scans.sum()), "scans", flush=True)


def saved(folder=BASE):
    d = pd.read_csv(
        folder / "matches.tsv", sep="\t", float_precision="round_trip", index_col="source_id"
    )
    s = pd.read_csv(folder / "hip.tsv", sep="\t", float_precision="round_trip")
    np.testing.assert_array_equal(d.gaia_source_id, d.index)
    np.testing.assert_array_equal(s.groupby("hip_id").size().loc[d.hip_id], d.hip_scans)
    v = unit(d.ra, d.dec) - velocity_position(d)
    np.testing.assert_allclose(d.sep_arcsec, np.linalg.norm(v, axis=1) * RAD, atol=1.0e-8)
    return d, s


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("hgca", "hip", "archive"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--out", type=Path, default=BASE)
    args = p.parse_args()
    prepare(args.hgca, args.hip, args.archive, args.out)
    saved(args.out)
