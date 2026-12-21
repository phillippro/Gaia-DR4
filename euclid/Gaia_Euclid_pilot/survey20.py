import pandas as pd
from query import query
m=pd.read_csv('matches.csv',dtype={'source_id':str})
a=m.groupby('source_id').agg({'ra_pred':'mean','dec_pred':'mean','mjd':lambda v:v.max()-v.min()})
b=a.loc[pd.read_csv('targets.csv',dtype={'source_id':str}).query('phot_g_mean_mag>17 and gof<3 and short>0').source_id]
for mode in ['wide_survey']:
 q='select top 1000 object_id,right_ascension,declination,flag_vis,flux_vis_psf from dr1.mer_catalogue_'+mode+' where '+' or '.join("1=contains(point('ICRS',right_ascension,declination),circle('ICRS',%.8f,%.8f,0.00035))"%(r.ra_pred,r.dec_pred) for r in b.itertuples())
 query('eas',q,mode+'20.csv')
