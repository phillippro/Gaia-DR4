"""Extract one row per usable CCD. The target file is an ESA AGIS 4.7 fixture."""
import pandas as pd
import numpy as np
import sys
d = pd.read_parquet(sys.argv[1])
assert (d.sourceId == 4472832822427129472).all()
rows = []
for i, r in d.reset_index(drop=True).iterrows():
    for t, a, w, e, used in zip(r.obsTimeTcb, r.scanPosAngle, r.centroidPosAl,
                                r.centroidPosErrorAl, r.usedByAgisAl):
        if used and np.isfinite(a+w+e) and e > 0:
            rows.append([i, (float(t)+r.obsTimeBaryCorr)/31557600e9-7.5,
                         a, r.parallaxFactorAl, w, e])
print(len(d),len(rows),d.ra0.iloc[0],d.dec0.iloc[0])
np.savetxt(sys.argv[2],rows)
