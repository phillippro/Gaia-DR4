"""Derive an empirical monotonic Gaia G dwarf luminosity relation, in magnitudes.
No full table redistributed. Rebuild with original E. Mamajek 2022.04.16 file, see README.
"""
from pathlib import Path
from urllib.request import urlopen
import csv,math,hashlib
D=Path(__file__).resolve().parent
URL='https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt'
def make(raw):
    assert b'Version 2022.04.16' in raw
    pts=[]
    for line in raw.decode(errors='replace').splitlines():
        p=line.split()
        if not p or p[0].startswith('#') or not p[0].endswith('V') or len(p)!=32:continue
        try:col,mg,mass=float(p[11]),float(p[13]),float(p[30])
        except ValueError:continue
        if not 0.078<=mass<=2.75:continue
        pts.append((mass,mg,col))
    # Merge equal masses and pool adjacent inversions of predicted MG against increasing mass.
    pts.sort()
    blocks=[]
    for i,(mass,mg,col) in enumerate(pts):
        blocks.append([mg,1])
        while len(blocks)>1 and blocks[-1][0]/blocks[-1][1]>blocks[-2][0]/blocks[-2][1]:
            value,count=blocks.pop()
            blocks[-1][0]+=value;blocks[-1][1]+=count
    smooth=[v/k for v,k in blocks for j in range(k)]
    assert len(pts)==len(smooth) and all(b[0]>a[0] for a,b in zip(pts,pts[1:]))
    assert pts[0][0]==.078 and pts[-1][0]==2.75
    with (D/'dwarf_G.csv').open('w',newline='') as h:
        w=csv.writer(h);w.writerow(['m_msun','M_G_monotone','bp_rp'])
        for (mass,_,col),g in zip(pts,smooth):w.writerow([mass,g,col])
    print(len(pts),hashlib.sha256(raw).hexdigest())
if __name__=='__main__':
    import sys
    make(Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urlopen(URL,timeout=75).read())
