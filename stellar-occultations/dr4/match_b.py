from pair_stars import query
from geometry import pairs
import pandas as pd
import numpy as np
from pathlib import Path
b=pd.read_csv('backscan.csv')
p=Path('bmatch.csv')
if not p.exists():p.write_bytes(query(np.arange(len(b)),b.ra.values,b.dec.values)[0])
s=pairs(b,[p],mode='B')
print('windows',len(b),'raw pairs',len(s),'windows with pairs',s.idx.nunique(),'stars',s.star.nunique(),'PM',s.pm_ok.sum())
print(s[['number_mp','star','epoch','v_mag','mag','near','tc','b','pm_ok','dr4_dt_s']].head(8).to_string(index=False))
s.to_csv('b_rank.csv',index=False)
