import pandas as pd
o=pd.read_csv('matches.csv',dtype={'source_id':str})
o['match_class']=o.review.map({False:'primary',True:'review'})
o['validation_code']=o.solution_type.map({'OrbitalAlternativeAcceleration':'K1A2','OrbitalAlternativeJerk':'K1A3'})
o.to_csv('Gaia_DR4_EPRV_links.csv',index=False)
p=o[~o.review].copy()
for x in [p,o]:
 print(x.groupby('archive').source_id.nunique(),x.groupby('solution_type').source_id.nunique(),x.source_id.nunique())
print(p.groupby('input_table').source_id.nunique())
s=p.groupby('source_id').agg(targets=('target',lambda x:' | '.join(sorted(set(x)))),archives=('archive',lambda x:' | '.join(sorted(set(x)))),models=('solution_type',lambda x:' | '.join(sorted(set(x)))),parallax_mas=('parallax','median'),min_sep_arcsec=('sep_arcsec','min'))
s.sort_values('parallax_mas',ascending=False).to_csv('Gaia_DR4_EPRV_stars.csv')
