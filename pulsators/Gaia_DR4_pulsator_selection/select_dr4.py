from common import tables
import json,math,glob,csv,collections,os

def n(v):
 try:return float(v)
 except:return None

def sep(ra,dec,r,d):return math.hypot((ra-r)*math.cos(math.radians(dec)),dec-d)*3600
rows=[]
for path in ['dsct_parent.json','rr_parent.json','tess_parent.json','sdb_parent.json']:rows+=json.load(open('pulsators/'+path))
allout=[];neighbours=[]
known_luminous={
 'KIC 4480321':'SB3', 'KIC 5219533':'SB3', 'KIC 6381306':'SB3',
 'KIC 7756853':'SB2', 'KIC 8975515':'SB2', 'KIC 11445913':'SB2', 'KIC 11572666':'SB2',
 'KIC 4660665':'SB2', 'KIC 6865077':'SB2', 'KIC 8692626':'SB2', 'KIC 10616138':'SB2', 'KIC 9775454':'SB2'}
for r in rows:
 row=dict(r);flags=[];missing=[]
 fm_calc=r['asini_au']**3/(r['period_d']/365.25)**2
 row['mass_function_recomputed_msun']=fm_calc
 if r.get('mass_function_msun') and abs(fm_calc/r['mass_function_msun']-1)>.15:
  flags.append('published_mass_function_differs_from_point_estimate_over_15pct')
 if r['name'] in known_luminous:
  flags.append('known_'+known_luminous[r['name']]+'_requires_flux_ratio_and_component_assignment')
 if r.get('special_caution'):flags.append(r['special_caution'])
 if r['star_class']=='delta_Scuti' and r.get('mass_function_msun',0)>=.45:flags.append('high_mass_function_luminous_companion_possible')
 path='pulsators/raw/gaia/'+r['name'].replace(' ','_')+'.tsv'
 m=tables(path).get('I/355/gaiadr3',[]) if os.path.exists(path) else []
 for x in m:
  raw=float(x['_r']);pmra=n(x['pmRA']);pmdec=n(x['pmDE']);ra=float(x['RA_ICRS']);dec=float(x['DE_ICRS'])
  # KIC and OGLE coordinates have J2000 equinox; choose minimum direct/backprop
  # because source coordinate epoch is heterogeneous. Both values retained.
  back=sep(r['ra'],r['dec'],ra-(pmra or 0)*16/3600000/math.cos(math.radians(dec)),dec-(pmdec or 0)*16/3600000)
  x['match_sep']=min(raw,back);x['backprop_sep']=back
  neighbours.append({'name':r['name'],**x})
 m.sort(key=lambda x:x['match_sep'])
 if not m:row.update(selection='unmatched');allout.append(row);continue
 g=m[0];row.update(gaia_dr3_source_id=g['Source'],gaia_ra_deg=float(g['RA_ICRS']),gaia_dec_deg=float(g['DE_ICRS']),separation_raw_arcsec=float(g['_r']),separation_backprop2000_arcsec=round(g['backprop_sep'],4),separation_best_arcsec=round(g['match_sep'],4),neighbours_3arcsec=len(m),second_separation_best_arcsec=round(m[1]['match_sep'],4) if len(m)>1 else None,Gmag=n(g['Gmag']),parallax_mas=n(g['Plx']),parallax_error_mas=n(g['e_Plx']),ruwe=n(g['RUWE']),ipd_frac_multi_peak=n(g['IPDfmp']),ipd_gof_harmonic_amplitude=n(g['IPDgofha']),visibility_periods=n(g['Nper']),astrometric_params_solved=g['Solved'],gaia_dr3_nss_flag=int(g['NSS'] or 0))
 row['existing_dr3_astrometric_nss']=bool(row['gaia_dr3_nss_flag']&1)
 row['parallax_snr']=row['parallax_mas']/row['parallax_error_mas'] if row['parallax_error_mas'] else None
 if row['ruwe'] and row['ruwe']>1.4:flags.append('high_RUWE_orbit_or_systematics')
 if row['existing_dr3_astrometric_nss']:flags.append('existing_DR3_astrometric_NSS_check_orbit_agreement')
 if row['gaia_dr3_nss_flag']&2:flags.append('existing_DR3_spectroscopic_NSS')
 if row['gaia_dr3_nss_flag']&4:flags.append('existing_DR3_eclipsing_NSS')
 if 0.9*365.25<=r['period_d']<=1.1*365.25:flags.append('near_one_year_parallax_degeneracy')
 if r['period_d']<30:flags.append('short_period_scan_sampling')
 if r['timing_type']=='PB2':flags.append('double_pulsator_photocentre_cancellation_risk')
 if r.get('orbit_component'):flags.append('multiple_timing_orbits')
 if r.get('timing_error_au') is None:flags.append('timing_uncertainty_not_in_retrieved_table')
 if r['period_d']>5.5*365.25:flags.append('partial_orbit_in_DR4')
 distance=None;distance_hi=None;distance_ok=False
 period_ok=True
 if r['star_class']=='RR_Lyrae':
  t=tables('pulsators/raw/rr_extra/'+r['name']+'.tsv')
  ds=[z for z in t.get('I/352/gedr3dis',[]) if z['Source']==g['Source']]
  vs=[z for z in t.get('I/358/vrrlyr',[]) if z['Source']==g['Source']]
  if ds:
   z=ds[0];distance=n(z['rgeo']);distance_hi=n(z['B_rgeo']);lo=n(z['b_rgeo']);row['distance_p16_pc']=lo;row['distance_p84_pc']=distance_hi
   distance_ok=bool(distance and lo and distance_hi and (distance_hi-lo)/(2*distance)<=.3)
   row['distance_method']='BailerJones2021_geometric_median';flags.append('Bayesian_geometric_distance_single_star_prior')
  periods=[n(z[k]) for z in vs for k in ['PF','P1O']];periods=[v for v in periods if v and v>0]
  diff=min([abs(v/r['pulsation_period_d']-1) for v in periods],default=None)
  row['pulsation_period_match_fraction']=diff;period_ok=diff is not None and diff<.001
  if not period_ok:flags.append('Gaia_pulsation_period_unverified')
  flags.append('RR_Lyrae_intrinsic_timing_Blazhko_caution')
 else:
  if row['parallax_snr'] and row['parallax_snr']>=5:
   p=row['parallax_mas'];err=row['parallax_error_mas'];distance=1000/p;distance_hi=1000/(p-err)
   row['distance_p16_pc']=1000/(p+err);row['distance_p84_pc']=distance_hi;distance_ok=True
   row['distance_method']='inverse_DR3_parallax_SNR_ge5_no_zero_point_correction'
  else:row['distance_method']='not_estimated_low_parallax_SNR';flags.append('distance_unreliable')
 row['distance_pc']=distance
 alpha=r['asini_au']*1e6/distance if distance else None
 alpha_low=r['asini_au']*1e6/distance_hi if distance_hi else None
 sig=max(10.,row['parallax_error_mas']*1000*math.sqrt(34/66)) if row['parallax_error_mas'] else None
 proxy=alpha/sig if alpha is not None and sig else None
 proxy_low=alpha_low/sig if alpha_low is not None and sig else None
 row.update(alpha1_sini_uas=alpha,alpha1_sini_at_distance_p84_uas=alpha_low,sigma_dr4_scaled_uas=sig,amplitude_precision_proxy=proxy,proxy_at_distance_p84=proxy_low,DR4_orbital_cycles=5.5*365.25/r['period_d'])
 if r['star_class']=='RR_Lyrae':row['alpha1_sini_at_8kpc_uas']=r['asini_au']*125
 match_ok=g['match_sep']<=.5 and not(len(m)>1 and m[1]['match_sep']<.5)
 if not match_ok:missing.append('ambiguous_or_offset_match')
 astro_ok=(g['Solved'] in ('31','95') and (row['visibility_periods'] or 0)>=12 and row['ipd_frac_multi_peak'] is not None and row['ipd_frac_multi_peak']<=10)
 if not astro_ok:missing.append('astrometry_quality')
 if not distance_ok:missing.append('distance_precision')
 if not period_ok:missing.append('RR_period_verification')
 timing_ok=(r['timing_type'] not in ('Q2','Q3','PB2') and (r.get('timing_error_au') is None or r['timing_error_au']/r['asini_au']<=.3) and not r.get('orbit_component'))
 if not timing_ok:missing.append('timing_quality_or_photocentre_complexity')
 signal_ok=proxy_low is not None and proxy_low>=3
 if not signal_ok:missing.append('proxy_p84_below_3_or_missing')
 if r['period_d']>5.5*365.25:missing.append('period_longer_than_DR4')
 qualified=match_ok and astro_ok and distance_ok and period_ok and timing_ok and signal_ok
 if qualified and r['period_d']<=5.5*365.25:
  row['selection']='DR3_astrometric_benchmark' if row['existing_dr3_astrometric_nss'] else 'DR4_confirmation_candidate'
  row['priority']='A' if proxy_low>=5 and 'near_one_year_parallax_degeneracy' not in flags else 'B'
 elif qualified and r['period_d']<=11*365.25:row['selection']='partial_orbit_extension';row['priority']='C'
 else:row['selection']='not_in_shortlist';row['priority']=''
 if r['name'] in known_luminous and row['selection']=='DR4_confirmation_candidate':
  row['selection']='complex_luminous_system';row['priority']='model_photocentre_first'
 row['exclusion_reasons']=';'.join(missing);row['cautions']=';'.join(flags)
 row['signal_assumption']='primary_star_scale_not_photocentre;faint_companion_assumed'
 allout.append(row)
allout.sort(key=lambda x:-(x.get('proxy_at_distance_p84') or -1))
keys=['name','star_class','sample','selection','priority','gaia_dr3_source_id','gaia_ra_deg','gaia_dec_deg','Gmag','period_d','asini_au','distance_pc','distance_method','alpha1_sini_uas','amplitude_precision_proxy','proxy_at_distance_p84','ruwe','gaia_dr3_nss_flag','cautions']
keys+=list(dict.fromkeys(k for r in allout for k in r if k not in keys))
os.makedirs('pulsators/results',exist_ok=True)
def write(name,data):
 with open('pulsators/results/'+name,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
write('Gaia_DR4_pulsator_candidates.csv',[r for r in allout if r['selection']=='DR4_confirmation_candidate'])
write('Gaia_DR3_pulsator_benchmarks.csv',[r for r in allout if r['selection']=='DR3_astrometric_benchmark'])
write('Gaia_pulsator_partial_orbits.csv',[r for r in allout if r['selection']=='partial_orbit_extension'])
write('Gaia_pulsator_complex_systems.csv',[r for r in allout if r['selection']=='complex_luminous_system'])
write('Gaia_pulsators_full_screening.csv',allout)
json.dump(allout,open('pulsators/results/full_screening.json','w'),indent=2)
print('ROWS',len(allout),'unique stars',len(set(r['name'] for r in allout)))
for c in ['delta_Scuti','RR_Lyrae','sdB']:print(c,collections.Counter(r['selection'] for r in allout if r['star_class']==c))
for c in ['delta_Scuti','RR_Lyrae','sdB']:
 print('TOP',c)
 for r in [z for z in allout if z['star_class']==c and z['selection']!='not_in_shortlist'][:8]:print(r['name'],r['selection'],round(r['period_d'],2),round(r.get('Gmag') or 0,2),round(r.get('proxy_at_distance_p84') or 0,2))
