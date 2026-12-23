"""Rebuild the DR17 APOGEE DistMass comparison for Gaia source 3675257498632709248.
The mass models share the same signal. They are sensitivity scales only.
"""
from pathlib import Path
from hashlib import sha256
import csv
import io
import sys
import requests
from astropy.io import fits

URL = "https://dr17.sdss.org/sas/dr17/env/APOGEE_DISTMASS/APOGEE_DistMass-DR17_v1.6.1.fits"
NAME = "2M12435260-0831484"
ROW, WIDTH, HEADER, SIZE = 382365, 337, 11520, 247337280
FIRST, COUNT = 382266,205

def fetch(start,n,checksum):
    stop=start+n-1
    if len(sys.argv)==2:
        with Path(sys.argv[1]).open('rb') as f:
            f.seek(start)
            block=f.read(n)
    else:
        key=f"bytes={start}-{stop}"
        with requests.get(URL,headers={'Range':key},timeout=70,stream=True) as req:
            assert req.status_code==206 and req.headers["Content-Range"]==f"bytes {start}-{stop}/{SIZE}"
            block=req.content
    assert len(block)==n and sha256(block).hexdigest()==checksum
    return block

def main():
    head=fetch(0,65536,'e1a1262f8b3be721c48cb389f5af5f01acdc58ae6d4573ba962e5e9c185c7234')[:HEADER]
    data=fetch(HEADER+WIDTH*FIRST,COUNT*WIDTH,'966c722ce1d0a9a9fde1a96fd945f6d377983d76f01372079ac0f19b9947522e')
    # Limit the HDU to the extracted block for reading. Drop obsolete checksums.
    primary=fits.Header.fromstring(head[:2880])
    table=fits.Header.fromstring(head[2880:])
    assert table['NAXIS1']==WIDTH and table['NAXIS2']==733901
    table['NAXIS2']=COUNT
    for k in ('CHECKSUM','DATASUM'):
        if k in table:del table[k]
    packed=primary.tostring().encode()+table.tostring().encode()+data+bytes((-len(data))%2880)
    with fits.open(io.BytesIO(packed)) as hdus:
        rows=hdus[1].data
        r=rows[ROW-FIRST]
        assert r['APOGEE_ID']==NAME and sum(rows['APOGEE_ID']==NAME)==1
        keys='APOGEE_ID APSTAR_ID TEFF LOGG M_H C_FE N_FE MASS_COR_SS MASS_COR_MO MASS_COR_TW MASS_ERR BITMASK'.split()
        out=dict(source_id='3675257498632709248',zero_based_row=ROW)
        out.update({k:r[k] for k in keys})
    with open('distmass.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out.keys(),lineterminator='\n')
        w.writeheader();w.writerow(out)
    print(out)

if __name__=='__main__':main()
