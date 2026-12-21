from geom import *
from components import read
import warnings
warnings.filterwarnings('ignore',category=FutureWarning)
os.makedirs('result',exist_ok=True)
def save(d,f):
 d.to_csv('result/'+f+'.csv',index=False,float_format='%.12g')
def comb(d):
 return '|'.join(sorted(set(d.dropna().astype(str))))
def summary(d):
 return d.groupby('source_id').agg(n_obs=('obs_id','nunique'),n_days=('day','nunique'),t0=('t_min','min'),t1=('t_min','max'),instruments=('instrument_name',comb))
def show(d):
 s=[set(d[d.mission==k].source_id) for k in 'hj'];return [len(i) for i in s]+[len(s[0]&s[1]),len(s[0]|s[1])]
def build():
 rows=[]
 for f in glob.glob('done/*'):
  if os.path.getsize(f)>50:
   path=f.split('_')[-2].split('-')[0]
   a=pd.read_csv(f);a['level']=1 if '1' in path else 2
   rows.append(a)
 d=pd.concat(rows,ignore_index=True);print('raw IDs',d.source_id.nunique())
 # source tables
 ids=set(d.source_id)
 m=pd.read_csv('multi.csv').merge(pd.read_csv('elements'),on=['source_id','solution_type'],how='left')
 m=m.sort_values('semi_major_axis',ascending=False)
 acc=[];allid=[]
 for f in files('a'):
  out='cache/gaia'+f[2:]
  if not os.path.exists(out):pd.read_csv(f).to_pickle(out)
  a=pd.read_pickle(out);allid.append(a.source_id.values);acc.append(a[a.source_id.isin(ids)])
 a=pd.concat(acc,ignore_index=True);aa=set(np.concatenate(allid));mm=set(m.source_id)
 print('gaia rows, unique A,M,both,union',sum(map(len,allid)),len(m),len(aa),len(mm),len(aa&mm),len(aa|mm))
 b=m[m.source_id.isin(ids)]
 save(a,'acceleration');save(b,'multiple')
 g=pd.concat([b,a],ignore_index=True).drop_duplicates('source_id')
 g['A']=g.source_id.isin(aa);g['M']=g.source_id.isin(mm)
 g=g.merge(read('g').drop_duplicates('source_id'),how='left',on='source_id')
 g['acc']=np.hypot(g.acceleration_ra,g.acceleration_dec)
 g['snr']=g.parallax/g.parallax_error
 g['rho_max_01']=np.sqrt(3.94784*g.parallax.clip(lower=0)**3/g.acc.where(g.acc>0))
 d=d.sort_values('edge_arcsec',ascending=False).drop_duplicates(['mission','obs_id','source_id','level','t_min'])
 print('levels',show(d[(d.edge_arcsec>=0)&(d.level==2)]),show(d[(d.edge_arcsec>=0)&(d.level==1)]))
 d=d.sort_values('level',ascending=False).drop_duplicates(['mission','obs_id','source_id','t_min'])
 print('all',show(d[d.edge_arcsec>=0]))
 d['day']=np.floor(d.t_min)
 good=['ACS/WFC','ACS/HRC','WFC3/UVIS','WFC3/IR','WFPC2/PC','WFPC2/WFC','NICMOS/NIC1','NICMOS/NIC2','NICMOS/NIC3','NIRCAM/IMAGE','NIRISS/IMAGE','MIRI/IMAGE']
 d['ok']=(d.level==2)&(d.edge_arcsec>=1)&(d.t_exptime>0)&d.instrument_name.isin(good)&~d.obs_id.str.startswith('hst_')&d.source_id.isin(g[g.pmra.notna()].source_id)
 d['geom_ok']=d.ok
 rel=pd.concat([pd.read_csv(f) for f in glob.glob('rel/*') if '.' not in f]).drop_duplicates('obs_id')
 d=d.merge(rel,how='left',on='obs_id')
 d['ok'] &= ((d.mission=='h') | d.observing_mode.isin(['NRC_IMAGE','NIS_IMAGE','MIR_IMAGE'])) & ((d.obs_release_date.fillna('9999')<'2026-12-20')|((d.mission=='h')&(d.t_min<60500)))
 print('mode check',d[d.geom_ok & (d.mission=='j')].observing_mode.value_counts(dropna=False).to_dict())
 print('pre-release',show(d[d.geom_ok]))
 save(d,'observations')
 d=d[d.edge_arcsec>=0];v=d[d.ok]
 print('inst',d.groupby('instrument_name').source_id.nunique().to_dict())
 print('obs',len(d),len(v),show(v),'no pm',g.pmra.isna().sum())
 print('early',show(v[v.t_min<56880]),'bright',show(v[v.source_id.isin(g[g.phot_g_mean_mag<13].source_id)]))
 print('A M shared',*[show(v[v.source_id.isin(z)]) for z in [aa,mm,aa&mm]])
 g=g[g.source_id.isin(d.source_id)].copy()
 for k in 'hj':
  g[k+'_cover']=g.source_id.isin(d[d.mission==k].source_id)
  g=g.merge(summary(v[v.mission==k]).add_prefix(k+'_'),on='source_id',how='left')
 g=g.merge(summary(v),on='source_id',how='left');g['span_days']=g.t1-g.t0
 print('multi obs, days,span>180,yr',*[int(z.sum()) for z in [g.n_obs>=2,g.n_days>=2,g.span_days>=180,g.span_days>=365]])
 for k in 'hj':
  y=g[g[k+'_n_obs']>=1]
  print(k,len(y),sum(y[k+'_n_obs']>=2),sum(y[k+'_t1']-y[k+'_t0']>=180))
 save(g,'targets')
 return g,v
if __name__=='__main__':build()
