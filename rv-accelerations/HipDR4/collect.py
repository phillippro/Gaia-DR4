"""Assemble stage cuts and parameter tables. IDs remain 64-bit integers."""
from joint import mass
from assess import quality,analyze
import pandas as pd,numpy as np,glob
from pathlib import Path
def combine(pattern):
 files=sorted(glob.glob(pattern)); x=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True)
 return x.drop_duplicates('source_id').set_index('source_id').sort_index()
def annotate(z,compare=True):
 z=quality(z.rename_axis('source_id').reset_index()).set_index('source_id')
 h=pd.read_csv('phot/hosts.csv',index_col=0)
 w=pd.read_csv('vel/wilson.csv',index_col=0).rename(columns={'twin_warn':'wilson_warn'})
 v=pd.read_csv('vel/rvscan.csv',index_col=0)
 z=z.join(h[['nss_kepler','openorbit','no_kepler','no_orbit','no_prior_strict','no_prior_known','known_planet','phot_g_mean_mag','dG','dwarf','twin_warn','spec_warn','blend_warn','clean_host','spec_trend','asoi','resolved','vim','M1_origin','M1_lo','M1_hi','plx_cmd','plx_snr']]).join(w[['wilson_warn','q_grid']]).join(v[['short_warn','long_curve']])
 z=z.join(pd.read_csv('knownbin/known.csv',index_col=0)[['hd','known_any','known_5_50','check_any','sb9_two_K','orb6','sb9']])
 z['literature_flag']=z.hip.isin([106931,3850])
 z['unlisted']=z.no_prior_known&~z.known_any&~z.check_any&~z.literature_flag
 z=z.join(analyze(z.reset_index()).set_index('source_id'))
 z['veto']=z.spec_warn|z.blend_warn|z.twin_warn|z.wilson_warn.eq(True)|z.twin_possible|z.vim|z.short_warn.eq(True)
 z['plx_ok']=np.abs(z.plx/z.plx_cmd-1)<.10
 z['clean']=z.clean_host&z.twin_scope&~z.veto&z.plx_ok
 z['stable']=z.stable.eq(True) if 'stable' in z else False
 z['selected']=z.joint&z.stable&~z.veto&z.plx_ok
 z['curve']=z.selected&(z.drvt>=9)
 z['sub']=z.clean&z.no_prior_known&z.Mdark.between(0,80,inclusive='left')&z.in_band
 z['kgood']=z.zK.abs().lt(3)
 z['sub_joint']=z['sub']&z.selected&z.kgood
 z['sub_follow']=z['sub']&z.iad_strict&z.rv_ok&(z.chiG<3)&(z.chiR<4)&(z.chiH<3)&(z.e<.95)&(z.eP<.25*z.P)&(z.ea0<.5*z.a0)&(z.dast>=75)&(z.ng>=20)
 z['cat_period']=np.nan
 if compare:
  pri=pd.read_csv('phot/priors.csv')
  pri=pri[~pri.kind.eq('pulsation')&pri.P_yr.between(5,50)].copy()
  pri['pred']=pri.source_id.map(z.P)
  pri['dlog']=abs(np.log(pri.pred/pri.P_yr))
  prior=pri.sort_values('dlog').drop_duplicates('source_id').set_index('source_id')
  z['cat_period']=prior.P_yr;z['cat_name']=prior.catalog
  z['period10']=abs(z.P/z.cat_period-1)<.1
 return z
def write(z,name):
 z=z.sort_index()
 z.to_parquet('results/'+name+'.parquet')
 z.to_csv('results/'+name+'.csv',float_format='%.11g')
def main():
 Path('results').mkdir(exist_ok=True)
 raw=combine('fits/[abf]*.parquet')
 ref=combine('deep/*_ref.parquet')
 dark=combine('deep/*_dark.parquet')
 raw=raw.dropna(subset=['P'])
 z=annotate(pd.concat([raw[~raw.index.isin(ref.index)],ref]).sort_index());z['refined']=z.index.isin(ref.index)
 z['selected']&=z.refined;z['curve']&=z.refined
 d=annotate(dark)
 files=sorted(glob.glob('profiles/*.parquet'))
 if files:
  profiles=pd.concat([pd.read_parquet(q) for q in files],ignore_index=True)
  profiles.to_parquet('results/profiles.parquet',index=False)
  def addprof(x,kind):
   c=profiles[profiles.model.eq(kind)].drop_duplicates('source_id').set_index('source_id')
   x=x.join(c['gap_profile alt_profile improve best_profile e_profile i_profile M_profile'.split()])
   x['passes_profile']=(x.gap_profile>=9)&(x.improve<=4)
   x['preprofile']=x.selected
   if kind=='free':
    for k in ('selected','curve','sub_joint'):x[k]&=x.passes_profile
   return x
  z=addprof(z,'free'); d=addprof(d,'dark')
 else:
  z['preprofile']=z.selected;z['passes_profile']=False
  d['gap_profile']=np.nan;d['improve']=np.nan
 d=d.join(z[['P','e','inc','K','eK','Mdark','chi','gap','drv','eP','selected','ast_shape','joint']].add_prefix('free_'))
 d['agree']=(abs(d.free_P/d.P-1)<.2)&(abs(d.free_inc-d.inc)<25)&(d.chi-d.free_chi<9)
 d['priority']=d.sub_follow&d.agree&d.stable&(d.gap>=4)&(d.gap_profile>=4)&(d.improve<=4)&(d.Mhigh<80)
 d['alternative']=d.sub_follow&d.agree&d.stable&(d.improve<=4)&(d.Mhigh<80)
 d['M20min']=[mass((r.a0/r.plx)**3/r.P**2,.8*r.M1) for r in d.itertuples()]
 d['M20max']=[mass((r.a0/r.plx)**3/r.P**2,1.2*r.M1) for r in d.itertuples()]
 d['rank_metric']=np.log1p(np.minimum(d.gap,d.gap_profile.fillna(0)).clip(0,200))+np.log1p(d.drv.clip(0,50))/3+np.log1p(d.dast.clip(0,1e4))/5+1.*d.stable+1.*d.agree-2*d.eP/d.P
 z=z.join(d[['P','Mdark','Mlow','Mhigh','gap','stable','agree','priority']].add_prefix('dark_'))
 z['secure_sub']=z.sub_joint&z.dark_agree.eq(True)&z.dark_stable.eq(True)&z.dark_Mhigh.lt(80)&z.Mhigh.lt(80)
 if glob.glob('nohip/*.parquet'):
  nohip=combine('nohip/*.parquet')
  z=z.join(nohip['P e K inc Mdark gap eP ast_shape one_mode rv_support'.split()].add_prefix('nohip_'))
  z['nohip_same']=z.nohip_one_mode.eq(True)&z.nohip_rv_support.eq(True)&(abs(z.nohip_P/z.P-1)<.2)
 if glob.glob('wild/*.parquet'):
  wild=pd.concat([pd.read_parquet(q) for q in sorted(glob.glob('wild/*.parquet'))],ignore_index=True)
  wild.drop_duplicates(['source_id','dark'],inplace=True)
  wild.to_csv('results/wild.csv',index=False)
  z=z.join(wild[~wild.dark].set_index('source_id').drop(columns=['dark','hip']))
  d=d.join(wild[wild.dark].set_index('source_id').drop(columns=['dark','hip']))
  z['strict']=z.selected&z.kgood&z.bP20.ge(.9)&~z.sb9_two_K
  z['strict_curved']=z.strict&(z.drvt>=9)
  z['secure_sub']&=z.strict&z.unlisted
  d['watch']=d.sub_follow&d.unlisted&d.stable&d.agree&(d.improve<=4)&(d.Mhigh<80)
  d['priority']&=d.unlisted
  d['rvweak']=d.free_K<3*d.free_eK
  d['compact']=d.watch&(d.bP20>=.70)&(d.bMass80>=.80)
  d['rank_metric']+=1.5*d.bP20.fillna(0)+d.bMass80.fillna(0)
  z=z.join(d[['watch','compact','sub_follow','rank_metric','bP20','bM16','bM84','alt_profile','gap_profile','K']].add_prefix('dark_'))
  z[z.strict].to_csv('results/strict.csv',float_format='%.11g')
  d[d.watch].sort_values('rank_metric',ascending=False).to_csv('results/watch.csv',float_format='%.11g')
  print('strict and catalogue flags')
  print(z[z.strict][['strict','strict_curved','no_kepler','no_prior_known','unlisted','nohip_same','secure_sub']].sum().to_dict())
  print(d[d.watch].sort_values('rank_metric',ascending=False)['hip hd P Mdark K gap_profile alt_profile free_K free_eK bP20 bMass80'.split()].round(2).head(12).to_string(index=False))
 for name,t in [('joint',z),('constrained',d)]:write(t,name)
 for name,t in [('accepted',z[z.selected]),('followup',d[d.sub_follow].sort_values('rank_metric',ascending=False)),('double_miss',z[z.selected&z.no_kepler]),('conditional_sub',d[d['sub']].sort_values('rank_metric',ascending=False))]:
  t.to_csv('results/'+name+'.csv',float_format='%.11g')
 print('N, joint, refined, constrained',len(z),z.joint.sum(),len(ref),len(d))
 print(z.groupby(['no_kepler'])[['coverage','in_band','ast_shape','one_mode','joint','selected','curve','clean','sub','sub_follow','sub_joint','secure_sub']].sum().to_string())
 print(d[['sub','sub_follow','priority']].sum().to_dict())
 print('joint-stable',(z.joint&z.stable).sum(),'veto',(z.joint&z.stable&z.veto).sum(),'joint with priors',z[z.selected&z.cat_period.notna()].period10.value_counts().to_dict())
 print(d[d.sub_follow].nlargest(6,'rank_metric')['hip P e inc K Mdark Mhigh free_P free_Mdark eP drv gap stable agree priority'.split()].round(2).to_string(index=False))
 if Path('fits/cat.parquet').exists():
  c=pd.read_parquet('fits/cat.parquet').dropna(subset=['P']).set_index('source_id')
  b=z.join(c[['P','e','inc','a0','K','Mdark']].add_prefix('cat_approx_'))
  b=b[b.cat_approx_P.notna()]
  b['diff_P']=abs(b.cat_approx_P/b.P-1)
  b[['hip','P','e','K','Mdark','selected','cat_approx_P','cat_approx_e','cat_approx_K','cat_approx_Mdark','diff_P']].to_csv('results/catalog_comparison.csv')
  print(b[b.selected].diff_P.describe().to_dict())
if __name__=='__main__':main()
