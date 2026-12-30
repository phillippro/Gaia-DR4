from field import *
from getal import run
Path=pathlib.Path
Path('astro').mkdir(exist_ok=True)
def select(i):
 r=table(f'ref{i}');s=table(f'v{i}').iloc[0]
 q=((r.Gmag-s.Gmag)/.5)**2+((pd.to_numeric(r['BP-RP'],errors='coerce')-s['BP-RP'])/.6)**2+((r.RA_ICRS-s.RA_ICRS)**2+(r.DE_ICRS-s.DE_ICRS)**2)/.25
 b=r.loc[q.nsmallest(36).index];b.to_csv(f'field{i}.csv',index=False);print(i,len(b),flush=True);run((i,b.Source.tolist()))
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(select,range(3)))
