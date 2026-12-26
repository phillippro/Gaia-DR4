"""Reconcile Gaia main source counts with underlying AGIS and DataLink selections."""
from paths import *
import astrometry as ast
def main():
    data=out('epoch_statistics')
    agis=inp('single226')
    flags=inp('spur226')
    assert set(data.source_id)==set(agis.source_id)
    a=data.merge(agis,how='left',on='source_id',validate='one_to_one')
    sizes=[]
    for i in a.itertuples():
        d=read(ast.epoch_location(i.source_id),['source_id','used_by_agis_al','transit_id'])
        good=(ast.array(d.used_by_agis_al)==1)
        n=good.sum(1)
        sizes.append((int(n.sum()),int(n[n<5].sum()),int((n>=5).sum())))
    a[['agis','small_visits','kept']]=sizes
    a['missed']=a.astrometric_n_good_obs_al-a.agis
    assert (a.kept==a.n_visit).all() and np.all(a.agis-a.small_visits==a.used)
    b=a.merge(flags,on='source_id',how='left',validate='one_to_one',indicator='spur_match')
    b['main_matches']=b.published_good==b.astrometric_n_good_obs_al
    b['circular_days']=1./b.astro_circ_freq
    cols=['source_id','G','published_good','astrometric_n_good_obs_al','astrometric_n_obs_al','agis','small_visits','used','missed',
          'main_matches','ruwe','parallax','spur_match','astro_n_obs','astro_circ_freq','circular_days',
          'astro_circ_freq_fap','astro_circ_scanangle_freq_offset','astro_circ_scanangle_freq_fap','astro_scanangle_ampl35']
    save('source_audit',b[cols],16)
    print(len(a),'AGIS and flags',np.sum(a.missed==0),a.missed.sum(),a.agis.sum(),'removed',a.small_visits.sum(),
          'left',a.used.sum(),'main differs',(~b.main_matches).sum())
    for name,t in [('all',b),('G<4',b[b.G<4]),('G4-6',b[b.G>=4])]:
        print(name,len(t),len(t[t.spur_match=='both']),t.astro_n_obs.notna().sum(),t.astro_circ_freq.notna().sum())
    print(a.loc[a.missed!=0,['source_id','agis','missed']].head())
if __name__=='__main__':main()
