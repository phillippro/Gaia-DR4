"""Data integrity audit and compact export. Use --partial only for development."""
import numpy as np,pandas as pd,glob,sys,os
from pathlib import Path
def data():
 z=pd.read_parquet('results/joint.parquet')
 d=pd.read_parquet('results/constrained.parquet')
 return z,d
def dv(p,e,om,m,K,t0):
 m=m*np.pi/180+np.array(t0)[:,None]*2*np.pi/p
 E=m.copy()
 for k in range(30):
  E-=np.clip((E-e*np.sin(E)-m)/(1-e*np.cos(E)),-1,1)
 a=np.radians(om)
 return K*((np.cos(E)-e)*np.cos(a)-np.sqrt(1-e**2)*np.sin(E)*np.sin(a))/(1-e*np.cos(E))+K*e*np.cos(a)
def export(partial=False):
 p=pd.read_csv('parent.csv',index_col=0)
 z,d=data()
 h=pd.read_csv('phot/hosts.csv',index_col=0)
 assert z.index.dtype==np.int64 and z.index.is_unique and set(z.index)<=set(p.index)
 assert np.array_equal(z.hip,p.loc[z.index,'hip'])
 al=pd.concat([pd.read_parquet(f,columns=['source_id','transit_id','ra0','dec0','t','sig']) for f in sorted(glob.glob('al/*.parquet'))],ignore_index=True)
 al=al.drop_duplicates(['source_id','transit_id'])
 assert (al.groupby('source_id')[['ra0','dec0']].nunique()==1).all().all()
 assert (al.sig>0).all() and np.isfinite(al.to_numpy()).all()
 assert (al.groupby('source_id').size().reindex(z.index)==z.ng+z.nclip).all()
 assert np.isfinite(z[['P','M0','e','inc','omega','node','a0','K','chi']].values).all()
 assert (z.e.between(0,.973)&z.inc.between(0,180)&z.K.ge(0)).all()
 if not partial:
  assert set(p.index)==set(z.index)==set(al.source_id)
  assert (z.loc[z.joint,'gap_profile'].notna()).all()
  assert (z.loc[z.selected,'bP20'].notna()).all() and z.loc[z.selected,'nohip_P'].notna().all()
  assert (d.loc[d.sub_follow,'gap_profile'].notna()).all() and d.loc[d.sub_follow,'bP20'].notna().all()
  assert set(h.index[h.clean_host])<=set(d.index)
  assert len(z)==10307
 vs=pd.read_csv('vel/coverage.csv',index_col=0)
 cols='hip hd nh ng nr nd ninst span nclip iad_strict rv_ok coverage nss_kepler openorbit no_kepler no_prior_strict known_planet no_prior_known known_any check_any literature_flag unlisted twin_scope twin_possible twin_warn spec_warn blend_warn wilson_warn short_warn clean_host clean veto P eP e ee inc einc node enode omega eomega M0 eM0 Tperi a0 ea0 K eK Kdark zK plx pmra pmdec gamma persp_mas sigma_rv M1 M1_origin Mdark Mlow Mhigh Mrv chiG chiH chiR dast drv drvt gap Palt gap_profile alt_profile improve cat_name cat_period in_band ast_shape one_mode rv_support joint refined stable worstP frame_dP persp_dP noise_dP bP20 bP16 bP84 nohip_P nohip_same selected strict strict_curved secure_sub dark_P dark_Mdark dark_Mlow dark_Mhigh dark_K dark_gap dark_gap_profile dark_alt_profile dark_agree dark_bP20 dark_watch dark_compact'.split()
 summary=z[cols].copy()
 summary['hd']=summary.hd.astype('Int64')
 summary=summary.join(vs[['robust_G','robust_APN','robust_APS','robust_AP1','robust_MRS','robust_LRS','robust_n']].fillna(0).astype(int))
 summary.insert(0,'Gaia_DR4_ID',['Gaia DR4 '+str(i) for i in z.index])
 status=np.select([z.strict_curved,z.strict,z.dark_watch.eq(True),z.selected,z.joint,~z.rv_ok|(z.nd<=0),~z.coverage,~z.in_band],['strict_curved','strict','conditional_watch','screened','needs_review','no_robust_rv_contrast','limited_coverage','outside_5_50'],default='unresolved')
 summary.insert(1,'status',status)
 summary.to_csv('results/Hipparcos_DR4_10307.csv',float_format='%.9g',encoding='utf-8-sig')
 assert np.array_equal(pd.read_csv('results/Hipparcos_DR4_10307.csv',usecols=['source_id']).source_id,z.index)
 watch=d[d.watch].copy().sort_values('rank_metric',ascending=False)
 times=np.arange(2027.,2031.001,1/12)
 orbit=dv(*[watch[k].to_numpy() for k in ['P','e','omega','M0','K']],times-2017.5)
 watch['model_rv_range_ms']=np.ptp(orbit,axis=0)*1000
 watch['model_rv_27_30_ms']=(orbit[36]-orbit[0])*1000
 watch.to_csv('results/watch.csv',float_format='%.10g')
 pd.DataFrame((orbit-orbit[0])*1000,columns=['HIP'+str(k) for k in watch.hip],index=times).to_csv('results/conditional_delta_rv_ms.csv',index_label='Julian_year',float_format='%.8f')
 cut=z.coverage&z.ast_shape
 stages={'parent':np.ones(len(z),bool),'coverage':z.coverage,'period':z.coverage&z.in_band,'shape':cut,'unique':cut&z.one_mode,'joint':z.joint,'sensitivity':z.joint&z.stable,'veto_pass':z.preprofile,'profile':z.selected,'strict':z.strict,'curved':z.strict_curved,'substellar':z.secure_sub}
 rows=[]
 for name,b in stages.items():
  w=z[b];rows.append(dict(stage=name,n=len(w),no_kepler=w.no_kepler.sum(),no_prior_known=w.no_prior_known.sum(),unlisted=w.unlisted.sum(),clean=w.clean.sum(),planet=w.Mdark.between(0,13,inclusive='left').sum(),BD=w.Mdark.between(13,80,inclusive='left').sum()))
 t=pd.DataFrame(rows).set_index('stage')
 t.to_csv('results/cuts.csv')
 print(t.to_string())
 a=z[z.strict]
 print('Coverage AL, Hip, RV',len(al),z.ng.sum(),z.nh.sum(),z.nr.sum(), 'wt',int(vs.robust_n.sum()))
 print('strict min mass',a.Mdark.min(),'missing M1',a.M1.isna().sum(),'low',a.Mlow.min(),'hip omitted',a.nohip_same.sum(),'consistency',a[a.cat_period.notna()].period10.value_counts().to_dict())
 print('watch',len(watch))
 print(watch['hip hd P e inc K eP Mdark Mlow Mhigh free_K free_eK gap_profile alt_profile bP20 bMass13 model_rv_range_ms'.split()].round(3).head(15).to_string(index=False))
if __name__=='__main__':export('--partial' in sys.argv)
