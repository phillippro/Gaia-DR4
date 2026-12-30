"""One exploratory position per JWST instrument. The floors below are analyst choices."""
from fetch import *
from astropy.io import fits
import numpy as np
def file(name):
    with open(HERE/(name+'.csv')) as f:return list(csv.DictReader(f))
def mid(g,key):return float(np.median([float(r[key]) for r in g]))
miri=file('miri_solution')
selected=[d for d in miri if d['channel'] in ['F1065C','F1140C']]
nir=file('nir_bands')
# The last pass uses the same wavelengths as individual passes. Do not double count it.
bands=[{x:mid([r for r in nir if r['band']==str(j)],x) for x in ('east','north')} for j in range(5)]
time=fits.getheader(DATA/NIR)['EXPMID']
a=[dict(camera='MIRI',mjd=mid(selected,'mjd'),east=mid(selected,'east'),north=mid(selected,'north'),tight=12.,working=25.,loose=50.),
   dict(camera='NIRSpec',mjd=time,east=mid(bands,'east'),north=mid(bands,'north'),tight=15.,working=35.,loose=75.)]
with open(HERE.parent/'inputs'/'gl758_jwst.csv','w') as f:
    w=csv.DictWriter(f,a[0].keys());w.writeheader();w.writerows(a)
print(a)

