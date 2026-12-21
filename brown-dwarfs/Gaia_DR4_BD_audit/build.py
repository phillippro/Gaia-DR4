import csv,math,zipfile
def read(f,k='source_id'):
 return {r[k]:r for r in csv.DictReader(open(f))}
m=read('ma');g=read('g');b=read('b');x=read('cross');p=read('ir','original_ext_source_id');o=read('orbit');o.update(read('mo'))
for s,r in read('more').items():
 g.setdefault(s,r);p[r['designation']]=r
notes={
'01561':'L2:–L3；优先重拟合，检查光谱复合性与近等光双星。|Cruz et al. 2018, doi:10.3847/1538-3881/aa9d8a',
'06890':'L3.5；优先重拟合，检查替代轨道及红色光谱。|https://doi.org/10.1086/592768',
'02428':'L3；学位论文双模板拟合偏好双星，需独立复核。|https://physics.byu.edu/docs/thesis/1429#page=34',
'07797':'已分辨AB，B可能是双星。检验222天信号是否来自三体或扫描效应。|https://doi.org/10.3847/1538-4365/aa5e4c',
'04740':'GJ 1001 BC，已分辨双褐矮星，剔除该行星解释。|Gaia DR4 Exoplanet Candidate Catalogue pp.43–44',
'05335':'DE0823-49，248天已知双褐矮星，用作对照。|https://arxiv.org/abs/1505.07972',
'03393':'L1，有X-Shooter光谱，建议检查重力、年龄和复合谱。|https://arxiv.org/abs/2507.16899',
'03689':'L2，核对高分辨成像和可能的多重性，勿与TWA 27混淆。|2008MNRAS.390.1517C',
'01612':'SPECULOOS目录线索，核对光谱型与宿主质量。|2021A&A...645A.100S',
'05231':'绝对J星等偏亮，SIMBAD分类低质量恒星，先核实宿主性质。|SIMBAD 2MASS J02202831-3719467',
'02796':'周期误差大，需更长基线及光谱。|2022MNRAS.511.6179L',
'03461':'核查红外自行及光谱，质量下界较高。|2014ApJ...783..122K',
'05033':'周期误差大，需确认宿主及轨道。|Gaia DR4 + 2MASS',
'05483':'超出75木星质量，未计入主样本。|Gaia DR4 + 2MASS',
'06099':'超出75木星质量，未计入主样本。|Gaia DR4 + 2MASS'}
with open('Gaia_DR4_BD_screening.csv','w',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow('sample ASOI DR4_ID DR3_ID 2MASS link_method RA_deg Dec_deg parallax_mas G J H Ks M_Jmag m1_ref m1_Mjup m2_lower_Mjup m2_upper_Mjup solution P_d P_err_d eccentricity 证据与建议 来源或检索线索'.split())
 for s,r in sorted(m.items(),key=lambda v:(v[0] not in b,float(v[1]['m2_lower']))):
  j=x[s]['original_ext_source_id'] or '07003664+3157266';a=g[s];v=p[j];n=o[s];c=r['gaia_candidate_id']
  w.writerow(['core' if s in b else 'outside',c,'DR4 '+s,'DR3 '+x[s]['dr3_source_id'],'J'+j,'DR3-2MASS' if x[s]['original_ext_source_id'] else 'literature',a['ra'],a['dec'],a['parallax'],a['phot_g_mean_mag'],v['j_m'],v['h_m'],v['ks_m'],round(float(v['j_m'])+5*math.log10(float(a['parallax']))-10,3),r['m1_ref'],round(float(r['m1'])*1047.35,3),round(float(r['m2_lower'])*1047.35,3),round(float(b[s]['m2_upper'])*1047.35,3) if s in b else '',r['solution_type'],*[round(float(n[k]),4) for k in ('period','period_error','eccentricity')],*notes[c[-5:]].split('|')])
