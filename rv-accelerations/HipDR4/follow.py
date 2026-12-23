"""Add the historical high-precision RV cross-check without changing uniform-sample counts."""
import pandas as pd,numpy as np
from pathlib import Path
def update():
 a=pd.read_csv('spectra/rvtest.csv',index_col='source_id')
 z=pd.read_parquet('results/joint.parquet');w=pd.read_csv('results/watch.csv',index_col='source_id')
 d=pd.read_csv('spectra/darktest.csv',index_col='source_id')
 q=pd.read_csv('spectra/fast.csv');q=q.sort_values('short_snr',ascending=False).drop_duplicates('source_id').set_index('source_id')
 p=pd.read_csv('spectra/nightly.csv')
 k=pd.DataFrame(index=z.index)
 k['precision_nights']=p.groupby('source_id').size().reindex(z.index,fill_value=0)
 k=k.join(q[['fast_flag','short_dt','short_dv','short_snr']])
 k['fast_flag']=k.fast_flag.eq(True)
 k=k.join(a['high_n extra_pass P e inc a0 K eK Mdark Mrv chiR gap_profile zK'.split()].add_prefix('extra_'))
 k=k.join(d[['P','Mdark','gap_profile','delta_chi_raw']].add_prefix('linked_'))
 k['caution']=k.fast_flag | (k.extra_high_n.notna()&~k.extra_extra_pass.eq(True))
 k.rename(columns={'extra_extra_pass':'extra_pass'},inplace=True)
 k['any_complete']=z.strict|k.extra_pass.eq(True)
 k['adopt_extra']=k.extra_pass.eq(True)
 k['any_curved']=z.strict_curved|(k.adopt_extra&a.drvt.reindex(z.index).ge(9))
 final=z.loc[k.any_complete].copy()
 for col in 'P e inc node omega M0 Tperi a0 plx K Mdark Mrv M1 Mlow Mhigh Kdark eP ee einc enode eomega eM0 ea0 eK bP20 gap_profile alt_profile drv drvt'.split():
  target=z[col].where(~k.adopt_extra,a[col].reindex(z.index))
  k['use_'+col]=target.where(k.any_complete)
  final[col]=target.reindex(final.index)
 final['adopt_extra']=k.adopt_extra;final['any_curved']=k.any_curved
 final[['hip','hd','adopt_extra','no_kepler','unlisted','known_planet','any_curved']+'P e inc node omega M0 Tperi a0 plx K Mdark Mrv M1 Mlow Mhigh Kdark eP ee einc enode eomega eM0 ea0 eK bP20 gap_profile alt_profile drv drvt'.split()].to_csv('results/union.csv',float_format='%.11g')
 k['retain_watch']=z.dark_watch.eq(True)&~k.caution
 k['recommend']=z.dark_compact.eq(True)&~k.caution
 w=w[ [col for col in w if col not in k] ].join(k)
 w.to_csv('results/watch.csv',float_format='%.11g')
 w[w.recommend].to_csv('results/priority_rv.csv',float_format='%.10g')
 file='results/Hipparcos_DR4_10307.csv'
 s=pd.read_csv(file,index_col='source_id')
 s=s[[col for col in s if col not in k]].join(k)
 s.loc[s.status.eq('conditional_watch')&s.caution,'status']='check_high_precision'
 s.loc[s.adopt_extra,'status']='extra_precision'
 s.to_csv(file,encoding='utf-8-sig',float_format='%.10g')
 assert s.index.is_unique and len(s)==10307 and not s.index.difference(z.index).size
 print('historical',len(a),a.extra_pass.sum(),'overlap',a[a.extra_pass].base_strict.sum(),'strict lost',a[a.base_strict&~a.extra_pass].shape[0])
 print(a[a.extra_pass][['hip','P','e','inc','K','Mdark','Mrv','base_strict','known_planet','no_kepler','unlisted']].round(3).to_string(index=False))
 print('watch',len(w),'retained',w.retain_watch.sum(),'recommended',w.recommend.sum())
 print(w[['hip','P','e','Mdark','free_K','free_eK','alt_profile','gap_profile','bP20','caution','recommend']].round(3).to_string(index=False))
if __name__=='__main__':update()
