"""Integrity and provenance checks for RVs. Never export raw RVs."""
import os,hashlib
import json
from pathlib import Path
import csv
import numpy as np
from predictions import OUTPUT,ROOT,table,rv_inventory,make
import model

def run():
    origin=model.ROOT
    rv=rv_inventory(make('main'))
    table(OUTPUT/'rv_inventory.csv',rv)
    k=np.loadtxt(origin/'HD4113_KECK.vels',skiprows=1,usecols=(0,1,2))
    z=np.genfromtxt(origin/'HD4113_activity_HIRES_Teklu2025.tsv',delimiter='\t',names=True,dtype=None,encoding='utf8')
    k=k[k[:,0].argsort()]
    z=z[z['BJD'].argsort()]
    assert len(k)==len(z)==26 and np.array_equal(k[:,0],z['BJD'])
    dv=k[:,1]-(z['RV_uncorrected_m_s']-z['NZP_correction_m_s'])
    ds=k[:,2]-np.hypot(z['eRV_uncorrected_m_s'],z['eNZP_m_s'])
    pfs=np.loadtxt(origin/'HD4113_PFS.vels',skiprows=1,usecols=(0,1,2,6))
    original=os.getenv("HD4113_PFS_ORIGINAL")
    orig=Path(original).expanduser() if original else None
    available=orig is not None and orig.is_file()
    post=pfs[pfs[:,0]>=2458119.5]
    _,count=np.unique(post[:,0].astype(int),return_counts=True)
    digest=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
    check=dict(keck_n=len(k),max_dv_mps=float(max(abs(dv))),max_ds_mps=float(max(abs(ds))),PFS_original_available=available,
        PFS_SHA_match=digest(orig)==digest(origin/'HD4113_PFS.vels') if available else None,
        n_post=len(post),median_sigma=float(np.median(post[:,2])),
        post_exposure_column=np.quantile(post[:,3],[.1,.5,.9]).tolist(),post_per_night=count.tolist())
    print(check,flush=True)
    assert check['max_dv_mps']<.002 and check['max_ds_mps']<.002 and check['PFS_SHA_match'] is not False
    (OUTPUT/'rv_audit.json').write_text(json.dumps(check,indent=2)+'\n')

if __name__=='__main__':run()
