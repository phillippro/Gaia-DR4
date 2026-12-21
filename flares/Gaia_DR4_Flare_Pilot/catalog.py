from dl import rows
import pandas as pd,glob
f={r['source_id']:int(r['num_flares']) for r in rows('low')+rows('all')}
assert len(f)==89355 and sum(f.values())==107847
x=pd.DataFrame({'num_flares':f});x.index.name='source_id'
groups=[]
for file in sorted(glob.glob('m_*.csv')+glob.glob('sec_*.csv')):
 t=file[:-4];tag=t.removeprefix('m_')
 d=rows(t)
 assert all(f[r['source_id']]==int(r['num_flares']) for r in d)
 groups.append(tag)
 x[tag]=x.index.isin(set(i['source_id'] for i in d))
for t in ['two_body_orbit','acceleration_astro','two_body_orbit_supp','acceleration_astro_supp','vim_fl']:
 d=rows('vim' if t=='vim_fl' else 's_'+t)
 ty={}
 for i in d:ty.setdefault(i['source_id'],set()).add(i['solution_type'])
 assert set(ty)==set(x.index[x[t]])
 x[t+'_model']=x.index.map({k:'|'.join(sorted(v)) for k,v in ty.items()}).fillna('')
x['VIM']=x.filter(regex='_model').apply(lambda s:s.str.contains('VIM')).any(axis=1)
x['core']=x[['two_body_orbit','acceleration_astro','vim_fl']].any(axis=1)
x['union']=x[groups].any(axis=1)
for g in groups+['VIM','core','union']:
 print(g,x[g].sum(),x.loc[x[g],'num_flares'].sum())
x['initial_pairs_only_flag']=x.index.isin({r['source_id'] for r in rows('multiplicity')})
x.sort_index().to_csv('flare_nss.csv')
