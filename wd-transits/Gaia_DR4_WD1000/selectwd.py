from getid import *
import numpy as np,glob
n=pd.concat([pd.read_csv(f,dtype={'source_id':str,'dr3_source_id':str}) for f in glob.glob('n[0-5]')+glob.glob('n4?') if open(f).read(9)=='source_id']).drop_duplicates()
n.to_csv('links.csv',index=False)
p=n[n.probable_match];p=p[~p.dr3_source_id.duplicated(False)&~p.source_id.duplicated(False)]
f=d.merge(p,left_on='DR3_source_id',right_on='dr3_source_id')
f['G_est']=f.absG.astype(float)+10-5*np.log10(f.parallax.astype(float))
print(len(n),len(f),f.angular_distance.describe(),f.magnitude_difference.abs().describe())
f=f[(f.angular_distance<1)&(f.magnitude_difference.abs()<.3)].sort_values(['G_est','source_id']).head(1000).copy()
print(len(f),f.G_est.describe(),f.source_id.isin(pd.read_csv('trans',dtype=str).source_id).sum());assert len(f)==1000
f.to_csv('targets.csv',index=False)
