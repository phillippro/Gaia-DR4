from pull import *
import pandas as pd,io
def table(f):
 rows=[l for l in open(f) if not l.startswith('#') and l.strip()]
 return pd.read_csv(io.StringIO(''.join(rows[:1]+rows[3:])),sep='\t')
def viz(c,p):return ('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':c,**p})
def go(i):
 s=table(f'v{i}').iloc[0];pos=f'{s.RA_ICRS} {s.DE_ICRS:+}'
 j={f'ref{i}':viz('I/355/gaiadr3',{'-c':pos,'-c.rd':0.65,'-out':'Source,Gmag,BP-RP,RUWE,RA_ICRS,DE_ICRS','RUWE':'<1.15','Gmag':f'{s.Gmag-1.1}..{s.Gmag+1.1}','-out.max':3000})}
 for k,c in enumerate(['I/311/hip2','III/286/allvis','II/246/out','II/328/allwise','V/164/dr5','III/283/ravedr6','J/MNRAS/508/4202/table1']):
  j[f'x{i}{k}']=viz(c,{'-c':pos,'-c.rs':12 if k==0 else 6})
 return j
if __name__=='__main__':pool({k:v for i in range(3) for k,v in go(i).items()})
