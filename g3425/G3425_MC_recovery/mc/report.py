from pathlib import Path
import pandas as pd
from scipy.stats import beta
p=pd.read_csv('mc/power.csv')
c=pd.read_csv('mc/null.csv')
print(c.to_string(index=False))
for (kind,m),g in p.groupby(['noise','method']):
 g=g.sort_values('vsini');ok=(g.simultaneous_lower>=.95)&(g.simultaneous_tail_upper<.05)
 print(kind,m, 'limit',g[ok.cummin()].vsini.max())
 print(g[g.vsini.isin([0,10,50,100,150,200])][['vsini','power','simultaneous_lower','obs_tail_p']].round(4).to_string(index=False))
print('grid')
print(p.pivot(index='vsini',columns=['noise','method'],values='power').round(3).to_string())
