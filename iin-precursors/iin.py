"""Python 3 + numpy. python iin.py ; optional --fetch needs astroquery (live service unvalidated).
S1=printed IIn subset, not CDS J/ApJ/907/99 full parent; S phases Table 4.
R1=Reguitti Table 1; R phases have separate reference. Coordinates prefer S.
References arXiv:2010.11196 and 2403.10398. No Gaia measurements embedded."""
import csv,io,sys
import numpy as np
data="""name,ra,dec,z,S_t0_JD,S_start_d,S_end_d,S_band_M,source,R_phase_d
SN2018eru,185.115828,41.79289029,0.03069,2458316.6,-202.2,-195.2,g-13.3,S1,
SN2018gho,246.8412533,39.1091986,0.033,2458366.4,-63.0,-14.0,g-15.2,S1,
SN2018hxe,221.0426466,62.89518,0.134,2458370.7,,,,S1,
SN2018kag,133.951979,3.64152020,0.02736,2458466.5,-48.1,-20.1,g-14.3,S1,
SN2019bxq,254.4938,78.6037,0.0139,2458555.8,-349.4,-342.4,g-13.0,S1R1,-3552:-18
SN2019cmy,227.2118369,40.7137261,0.0314,2458567.9,-13.4,-6.4,g-13.9,S1,
SN2019iay,200.27061809,8.1684897,0.0406,2458656.6,-34.2,-13.2,g-14.7,S1,
SN2019gjs,224.7381972,20.0529308,0.043,2458690.7,-97.2,-20.2,g-15.3,S1,
SN2019mom,28.9021955,53.5918978,0.0488,2458690.9,-342.5,-335.5,g-14.7,S1,
SN2019njv,304.98829689,15.37745280,0.01458,2458706.9,,,,S1R1,
SN2019fmb,186.68196,56.0757834,0.016,2458715.8,-125.3,-27.3,g-12.9,S1R1,-136:-19
SN2019sae,41.2693283,26.0714348,0.048,2458728.8,,,,S1,
SN2019aafe,349.0686877,48.4284178,0.075,2458740.8,-20.4,-6.4,g-16.9,S1,
SN2019vkl,29.1283206,18.4399406,0.064,2458808.6,-62.2,-6.2,g-16.0,S1,
SN2019vts,98.7642676,50.434783,0.0395,2458816.9,-41.5,-20.5,g-14.6,S1,
SN2019qny,53.24978869,-2.778198,0.048,2458827.0,-104.6,-90.6,g-15.4,S1,
SN2020iq,43.8321616,-11.4134991,0.096,2458832.6,-482.2,-454.2,r-15.9,S1,
SN2019zrk,174.9475073,19.9296524,0.0362,2458889.0,-55.5,-6.5,g-16.2,S1,
SN2020dcs,183.3561586,37.6993902,0.023958,2458894.9,-34.4,-6.4,r-15.1,S1,
SN2020dfh,265.506694,3.2008709,0.0293,2458903.1,-34.6,-20.6,r-15.2,S1,
SN2020edh,259.0999066,40.8081331,0.033,2458914.9,-692.5,-545.5,g-13.0,S1,
SN1994ak,138.5061250,40.1059722,0.0085,,,,,R1,
SN1999el,309.3238333,66.1031944,0.0044,,,,,R1,
SN2002A,110.6505833,71.5948611,0.0096,,,,,R1,
SN2002fj,130.1879167,-4.1273611,0.0147,,,,,R1,
SN2008fq,306.2758333,-24.8077778,0.0106,,,,,R1,
SN2009au,194.9416667,-29.6020833,0.00944,,,,,R1,
SN2010jl,145.7222083,9.4949444,0.0107,,,,,R1,
SN2010jp,94.1276250,-21.4100833,0.0091,,,,,R1,
SN2011A,195.2549583,-14.5263333,0.00892,,,,,R1,
SN2011fh,194.0583750,-29.4983333,0.00803,,,,,R1,<=-1235:0
SN2011js,42.0206667,-13.9641944,0.0139,,,,,R1,
PTF11qnf,86.2255833,69.1519167,0.01428,,,,,R1,
SN2013gc,121.7995000,-28.0573111,0.003406,,,,,R1,-1263:-230
SN2013ha,93.9577083,66.8387222,0.0131,,,,,R1,
SN2015bf,351.2042917,15.2811111,0.01424,,,,,R1,
SN2015da,208.1004583,39.6912778,0.00667,,,,,R1,
ASASSN-15lf,181.6898333,67.1566667,0.0083,,,,,R1,
SN2016aiy,197.1057917,-41.9806111,0.01,,,,,R1,-1070:-249
SN2016cvk,334.9557917,-40.6675556,0.0107,,,,,R1,-1117:-319
SN2016ehw,129.1562500,73.5846667,0.012,,,,,R1,
SN2017gas,304.2972917,58.2025000,0.01,,,,,R1,
SN2018lkg,106.6453750,63.8486944,0.0107,,,,,R1,
SN2019esa,118.7537083,-76.4119722,0.00589,,,,,R1,
SN2021foa,199.3014583,-17.2571583,0.008386,,,,,R1,-20:-1"""
rows=list(csv.DictReader(io.StringIO(data)))
assert len(rows)==45
open('targets.csv','w').write(data+'\n')
rng=np.random.default_rng(20270101)
with open('windows.csv','w') as out:
 print('name,startJD,endJD,covered_days,G_proxy',file=out)
 for r in rows:
  if not r['S_start_d']: continue
  a,b=[float(r['S_t0_JD'])+float(r[k]) for k in ('S_start_d','S_end_d')]
  g=float(r['S_band_M'][1:])+25+5*np.log10(4283*float(r['z']))
  print(r['name'],round(a,2),round(b,2),round(max(0,min(b,2458869.417)-a),2),round(g,2),sep=',',file=out)
# Box injections in normalized flux. Independent visits vs groups of two (same night).
# Baseline known; one-sided threshold per transit. Five in-event detections
# proxy for a new source with no other detections, not actual catalogue inclusion.
with open('simulation.csv','w') as out:
 print('groups,duration,G,p_time2,p_night2,p_signal2,p_signal2_and_5transits',file=out)
 for n in [50,25]:
  for d in [7,30,60,100,180]:
   for g in [19.5,20.5,21.5]:
    hits=rng.binomial(n,d/2000,100000)
    total=hits*(50//n)
    p=__import__('math').erfc((5-5*10**(.4*(20.5-g)))/2**.5)/2
    one=rng.binomial(hits,p)
    # allocate successful second visits to groups with/without a first success
    second_hit=rng.binomial(one,p) if n==25 else 0
    extra=rng.binomial(hits-one,p) if n==25 else 0
    good=one+extra>=2
    v=[round(x.mean()*100,3) for x in (total>=2,hits>=2,good,good & (one+extra+second_hit>=5))]
    print(n,d,g,*v,sep=',',file=out)
if '--fetch' in sys.argv:
 from astroquery.gaia import Gaia
 for r in rows:
  q=f"""SELECT source_id,ra,dec FROM gaiadr4.gaia_source WHERE
  1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['ra']},{r['dec']},3./3600))"""
  t=Gaia.launch_job_async(q).get_results()
  t.write(r['name']+'.csv',format='ascii.csv',overwrite=True)
  for i in t['source_id']:
   for prod in ['EPOCH_PHOTOMETRY','EPOCH_ASTROMETRY']:
    try:
     Gaia.load_data(ids=[str(i)],data_release='Gaia DR4',retrieval_type=prod,
       output_file=f"{r['name']}_{i}_{prod}.zip")
    except Exception as e: print('UNRESOLVED',i,prod,e)
