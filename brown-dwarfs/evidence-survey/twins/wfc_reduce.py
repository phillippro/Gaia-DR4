"""Inspect a full MAST WFC3 FLC, write a distortion-preserving cutout, and verify.

Set WFC_BAND=F606W to use the bluer filter list. The release flag is
limited to a temporary copy created for this experiment. It is never used
for the local stamp, source tables or any original user files.
"""
import sys
from pathlib import Path
from stream import convert,sha
from stamps import read,D,H,BAND,measure
from astropy.io import fits
def reduce(p):
    frame=p.name.split('_')[0]
    assert p.name==frame+'_flc.fits'
    old={r['frame']:r for r in read(D/'hst.csv') if r['band']==BAND}
    if BAND=='F606W':
        row,=[r for r in read(H/'mast.csv') if r['obs_id']==frame]
        assert row['instrument_name']=='WFC3/UVIS'
        assert float(row['em_min'])<5.e-7<float(row['em_max'])
    stamp=H/(p.name+'.gz')
    with open(p,'rb') as s:convert(s,frame,p.parent,verify=stamp.is_file())
    meta,values=measure(stamp,old)
    assert meta['flc_sha']==sha(p) and meta['frame']==frame
    if BAND=='F606W':
        assert abs(meta['mjd']-.5*(float(row['t_min'])+float(row['t_max'])))<5.e-6
        assert abs(meta['seconds']-float(row['t_exptime']))<.1
    print(meta['frame'],meta['mjd'],meta['seconds'],meta['flc_sha'])
    for v in values:
        print(v['fit'],*(round(v[r],4) for r in ('east','north','de','dn','flux_A','flux_B','res_scatter','max_count')))
    if '--release-verified' in sys.argv:
        assert 'bd-evidence-20261224' in p.resolve().parts
        assert p.is_file() and not p.is_symlink() and stamp.exists() and stamp!=p
        p.unlink()
if __name__=='__main__':reduce(Path(sys.argv[1]))

