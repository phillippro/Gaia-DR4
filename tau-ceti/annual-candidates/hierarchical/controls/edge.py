import pandas as pd,glob
a=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob('../db/*/*/control*.parquet'))],ignore_index=True).rename(columns={'phot_g_mean_mag':'G','bp_rp':'c'})
exclude=set(pd.read_csv('plan.csv').source_id)|set(pd.read_csv('colors.csv').source_id)|set(pd.read_csv('refs.csv').id)|set(pd.read_csv('training.csv').id)|set(pd.read_parquet('../db/OpenOrbit_DR4_NSS/candidates.parquet').index)
a=a[(~a.source_id.isin(exclude)) & (a.ruwe.between(.8,1.1)) & a.ipd_frac_multi_peak.eq(0)&a.c.between(1.95,2.27)&a.G.between(12.77,12.90)].sample(frac=1,random_state=34).iloc[:8]
a['target']=4329337685886978560;a['round']=18
a.to_csv('edge.csv',index=False)
pd.concat([pd.read_csv('plan.csv'),a],ignore_index=True).to_csv('master.csv',index=False)
