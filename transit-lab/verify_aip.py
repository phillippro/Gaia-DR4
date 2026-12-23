"""Validate integer identities and row counts, save per-source summary.
python verify_aip.py aip_ids.txt batch_result.dat
"""
from pathlib import Path
import csv,sys,numpy as np
from astropy.table import Table
def review(infile,tablefile):
    ids=Path(infile).read_text().split()
    assert all(t.isdigit() for t in ids) and len(set(ids))==len(ids)
    t=Table.read(tablefile,format="votable")
    print(len(t),'rows',len(set(t['source_id'])),'sources')
    assert t['source_id'].dtype.kind in 'iu' and t['transit_id'].dtype.kind in 'iu'
    assert not set(map(str,t['source_id']))-set(ids)
    assert len(set(zip(t['source_id'],t['transit_id'])))==len(t)
    g=np.isfinite(t['g_obs_time']+t['g_flux']+t['g_flux_error']).filled(False)
    g&=np.asarray((t['g_flux_error']>0).filled(False))
    print('finite G and positive error',g.sum())
    missing=[]
    with open(str(Path(tablefile).with_suffix(''))+'_audit.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['source_id','n_fov','n_g_finite_positive_error'])
        for sid in ids:
            ix=t['source_id']==int(sid)
            w.writerow([sid,ix.sum(),(ix&g).sum()])
            if ix.sum()==0:missing.append(sid)
    print('missing IDs',missing)
if __name__=='__main__':review(*sys.argv[1:])
