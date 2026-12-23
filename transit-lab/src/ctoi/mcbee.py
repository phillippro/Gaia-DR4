"""Attach McBee 2026 RNAAS, DOI 10.3847/2515-5172/aec2b9, archival initial classifications by exact CTOI."""
import pandas as pd,requests
from pathlib import Path
base='https://raw.githubusercontent.com/coracle-us/duo-transits/608118a8520f80d72d1b75a04f6926a73bb55031/singles/'
name='final_classification_2026-10-11_rnaas.csv'
if not Path(name).exists():
    r=requests.get(base+'results/'+name,timeout=120)
    r.raise_for_status()
    Path(name).write_bytes(r.content)
q=pd.read_csv('candidates.csv')
q['CTOI']=q.notes.str.extract(r'^CTOI (\d+\.\d+)')
f=pd.read_csv(name,dtype={'CTOI':str})
q=q.merge(f[['CTOI','TIC','cls','gaia_binary_flag','source','n_repeats']].rename(columns={'source':'image_source'}),on='CTOI',how='left',validate='1:1')
assert q.TIC.fillna(q.tic).eq(q.tic).all()
q['mcbee_class']=q.cls.fillna('unchecked')
q['context']=q.mcbee_class.map(lambda c:'historical_or_control' if c not in ('unchecked','single') else ('no_overlap' if c=='unchecked' else 'single_in_recheck'))
q.loc[q.tic.isin([159614322,229055790]),'context']='published_duo_candidate'
q.loc[q.tic.eq(147035057),'context']='secondary_eclipse_37.315d'
q[['tic','CTOI','t1_bjd','mcbee_class','gaia_binary_flag','image_source','n_repeats','context']].to_csv('mcbee.csv',index=False)
print(q.mcbee_class.value_counts())
