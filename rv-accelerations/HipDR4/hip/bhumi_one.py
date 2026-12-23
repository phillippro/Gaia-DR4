"""Inspect one Gaia DR4 source via Bhumi (Flatiron Institute) and write epoch astrometry.

Usage: python bhumi_one.py 219563023736832 --output source.csv.gz
Use --file existing.hdf5 for offline conversion. See the Gaia DR4 mirror's
usage guidance https://flathub.flatironinstitute.org/gaiadr4 . For bulk access
use archive services such as DataLink and Gaia@AIP or the Globus mirror.
Acknowledge ESA/Gaia/DPAC, Bhumi and the Flatiron Institute in uses of these
data. Gaia data license CC BY-NC 3.0 IGO.
"""
from pathlib import Path
import argparse, csv, gzip, io
import h5py
import numpy as np
import requests

FIELDS = """solution_id source_id transit_id ra0 dec0 agis_source_excess_noise
obs_time_tcb obs_time_bary_corr scan_pos_angle zeta parallax_factor_al
parallax_factor_ac colour_factor_al colour_factor_ac nu_eff_used_in_astrometry
nu_eff_error centroid_pos_al centroid_pos_ac calculated_pos_ac centroid_pos_error_al
centroid_pos_error_ac used_by_agis_al used_by_agis_ac transit_acq_flags
transit_proc_flags ccd_proc_flags multipeak blended ipd_error_al ipd_error_ac
g_mag g_class gates source_dist_to_last_ci ac_rate sub_pixel_coord mu""".split()

def serialize(v):
    if np.isscalar(v):
        if isinstance(v,np.floating):
            return "" if np.isnan(v) else str(float(v))
        return str(v)
    return " ".join(str(x) for x in np.asarray(v).tolist())

def extract(source_id, out, file=None):
    if file is None:
        response=requests.get(f"https://bhumi.flatironinstitute.org/dr4/api/download/{source_id}",timeout=100)
        response.raise_for_status()
        file=io.BytesIO(response.content)
    with h5py.File(file, "r") as f:
        raw=f["timeseries/epoch_astrometry"]
        d={k:raw[k][:] for k in FIELDS}
    n=len(d["source_id"])
    assert n>0 and np.all(d["source_id"]==source_id)
    assert len(set(d["transit_id"]))==n and all(len(v)==n for v in d.values())
    name=out.with_suffix(".tmp")
    with gzip.open(name, "wt", newline="") as fp:
        w=csv.writer(fp)
        w.writerow(FIELDS)
        for i in np.argsort(d["transit_id"]):
            w.writerow([serialize(d[k][i]) for k in FIELDS])
    name.replace(out)
    print(source_id,n,out)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_id",type=int)
    parser.add_argument("--file",type=Path)
    parser.add_argument("--output",type=Path)
    a=parser.parse_args()
    extract(a.source_id,a.output or Path(f"bhumi_{a.source_id}.csv.gz"),a.file)
