import numpy as np,pandas as pd,os,io
from scipy.spatial import cKDTree
def xyz(a,b):
 a,b=np.deg2rad(a),np.deg2rad(b)
 return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]).T
def viz(f):
 s=open(f).read().split('_RAJ2000\t_DEJ2000\t')[-1].split('\n\n')[0]
 d=pd.read_csv(io.StringIO('ra\tdec\t'+s),sep='\t',skiprows=[1,2],comment='#')
 for k in ['ra','dec']: d[k]=pd.to_numeric(d[k],errors='coerce')
 d['target']=d['Target' if f=='har' else 'Name'].str.strip()
 d['archive']={'har':'HARPS_RVBank','hir':'HIRES','carm':'CARMENES'}[f]
 if f=='carm':d['N']=d.NRVC
 if f=='hir':d['N']=d.Nrv
 return d[[k for k in ['archive','target','ra','dec','N','Karmn'] if k in d]].dropna(subset=['ra','dec'])
src=[viz(f) for f in ['har','carm','hir'] if os.path.isfile(f) and len(open(f).readlines())>300]
import json
d=pd.DataFrame([r[:5] for r in json.load(open('dace.json'))['stars']],columns=['target','ra','dec','shard','N'])
d['archive']='DACE'
src.append(d)
t=pd.concat(src,ignore_index=True);print(t.archive.value_counts())
cols=pd.read_csv('near.csv',nrows=0).columns.tolist()
l=[]
for f in ['near','supp','multi','ms','bright2']:
 if not os.path.exists(f+'.csv') or os.path.getsize(f+'.csv')<500:continue
 g=pd.read_csv(f+'.csv',dtype={'source_id':str},usecols=lambda x:x in cols+['solution_type','period'])
 if 'solution_type' not in g:g['solution_type']='JerkColour'
 g=g[g.solution_type!='OrbitalAlternativeMultiple'].dropna(subset=['pmra','pmdec','ra','dec'])
 g['input_table']=f
 print(f,g.solution_type.value_counts().to_dict())
 l.append(g)
g=pd.concat(l,ignore_index=True)
t['epoch']=np.where(t.archive=='DACE',2016,2000)
t.to_csv('targets.csv',index=False)
q=xyz(t.ra,t.dec)
r=g.ra-17.5*g.pmra/3.6e6/np.cos(np.deg2rad(g.dec));b=g.dec-17.5*g.pmdec/3.6e6
out=[]
for epoch,vec in [(2000,xyz(r,b)),(2016,xyz(g.ra-1.5*g.pmra/3.6e6/np.cos(np.deg2rad(g.dec)),g.dec-1.5*g.pmdec/3.6e6))]:
 i,j=cKDTree(q).sparse_distance_matrix(cKDTree(vec),3/206265,output_type='coo_matrix').nonzero()
 o=pd.concat([t.iloc[i].reset_index(drop=True).rename(columns={'ra':'target_ra','dec':'target_dec'}),g.iloc[j].reset_index(drop=True)],axis=1)
 o['sep_arcsec']=np.linalg.norm(q[i]-vec[j],axis=1)*206265;o['match_epoch']=epoch
 out.append(o[o.epoch==epoch])
o=pd.concat(out).sort_values('sep_arcsec').drop_duplicates(['archive','target','source_id','input_table'])
o['review']=(o.sep_arcsec>1)|(o.groupby(['archive','target']).source_id.transform('nunique')>1)
print(pd.crosstab(o.archive,o.review));print(pd.crosstab(o.solution_type,o.review));print(o.source_id.nunique(),o[~o.review].source_id.nunique())
o.to_csv('matches.csv',index=False)
