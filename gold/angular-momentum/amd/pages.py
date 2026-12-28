R=pd.read_csv('amd/ranks.csv').set_index(['sample','model','metric'])
C=pd.read_csv('amd/cdf.csv')
o=pd.read_csv('amd/refits.csv',dtype={'name':str})
obs=pd.read_csv('amd/observed.csv',dtype={'name':str})
def rank(group='solar',model='reference',metric='pairs'):
 return R.loc[(group,model,metric)]
def fmt(v):return f"{100*v['median']:.1f}%"
def interval(v):return f"{100*v.lo:.1f}–{100*v.hi:.1f}%"
page(1,'How dynamically cold is the Solar System?','Normalized angular momentum deficit   /   Gaia DR4, Hipparcos and California Legacy Survey velocities')
box(46,134,508,87,pale)
v=rank()
txt(59,173,fmt(v),26,'B',teal)
txt(60,198,'of giant pairs',10,'B',teal)
para(157,'Estimated share of pairs as dynamically cold as Jupiter and Saturn among solar-mass hosts. The 95% credible interval is '+interval(v)+'. With only three detected pairs in this subset, the inclination model materially affects the answer.',10,353,187)
hd(255,'How to read the comparison')
para(277,'A lower deficit means less orbital excitation. The curve shows the fraction of intrinsic two-giant systems at or below each deficit after correcting for missed planets. The shaded area is the pointwise 95% interval for the solar-mass sample.',10)
X=lambda a:85+449*(np.log10(a)+4)/4
Y=lambda a:539-179*a
for f0 in [0,.25,.5,.75,1]:
 box(85,Y(f0),449,.55,'#CDDCE1');txt(51,Y(f0)+3,str(int(100*f0))+'%',8,'R',gray)
for key,color in [('solar',teal),('all',rust)]:
 d=C[(C['sample']==key)&(C.group=='pairs')&(C.D>=.00009999)]
 if key=='solar':
    p=c.beginPath();p.moveTo(X(d.D.iloc[0]),800-Y(d.lo.iloc[0]))
    for xx,yy in list(zip(d.D,d.lo))+list(zip(d.D,d.hi))[::-1]:p.lineTo(X(xx),800-Y(yy))
    p.close();c.setFillColor(HexColor('#C1E6E2'));c.drawPath(p,stroke=0,fill=1)
 p=c.beginPath();p.moveTo(X(d.D.iloc[0]),800-Y(d['median'].iloc[0]))
 for xx,yy in zip(d.D,d['median']):p.lineTo(X(xx),800-Y(yy))
 c.setStrokeColor(HexColor(color));c.setLineWidth(1.8);c.drawPath(p)
x0=X(.001301074655)
box(x0,360,.8,179,ink);txt(x0+5,377,'Jupiter + Saturn',8,'B')
for D0 in [.0001,.001,.01,.1,1]:txt(X(D0)-10,555,str(D0),8,'R',gray)
txt(205,575,'Normalized AMD, logarithmic scale',9,'B')
txt(79,597,'●  Solar-mass stars',9,'B',teal);txt(306,597,'●  All retained stars',9,'B',rust)
hd(632,'The denominator matters')
para(654,'We compare systems hosting two giants of 0.25 to <13 Jupiter masses at 1 to <12 au. Jupiter and Saturn meet these cuts. The Solar System’s eight-planet value is shown separately. Apparent singles can be missed pairs, so we use detections and nondetections together.',10.1)
txt(46,726,'Pages 2–4   AMD study     /     Pages 5–8   Joint architecture     /     Pages 9–12   Orbital budget',8.6,'B',gray)
c.showPage()
page(2,'An eccentricity floor for each system','The orbital poles set how far the true normalized deficit lies above the coplanar limit.')
hd(145,'Measure excitation relative to each system’s invariable plane')
para(167,'For each planet use the circular weight w = m√a, the orbital weight h = w√(1 − e²) and the unit orbital pole n. The stellar factor cancels in the planetary approximation. For a pair with mutual inclination I, the normalized angular momentum deficit is',10)
txt(68,232,'D = 1 − √(h₁² + h₂² + 2h₁h₂ cos I) / (w₁ + w₂)',13,'B',teal)
para(258,'For any multiplicity, replace the square root with the norm of the vector sum of h n. Setting all poles parallel gives the minimum D at fixed masses, axes and eccentricities. This avoids choosing the sky plane as the reference.',10)
table(317,[['Solar reference','Coplanar floor','Including the poles'],['Jupiter and Saturn','0.001252','0.001301'],['Four giant planets','0.001148','0.001206'],['All eight planets','0.001147','0.001206']],[55,250,395],23)
para(432,'These are approximate J2000 values using JPL mean elements and system masses. The Jupiter–Saturn tilt is 1.252°. The rounded elements used in the earlier injection tests give D = 0.001361, shifting the estimated solar-mass pair rank from 8.1% to 8.4%.',9.8)
hd(501,'Seven pairs pass the period and mass screen')
rows=[['Host','Floor¹','Fit median','Central 95% of fit','2× error median']]
for a1 in o[o.scale==1].sort_values('floor50').itertuples():
 b1=o[(o.scale==2)&(o.name==a1.name)].iloc[0]
 host='HD '+a1.name+(' *' if a1.name in ['141399','108874','95128'] else '')
 rows.append([host,f'{a1.floor50:.5f}',f'{a1.D50:.4f}',f'{a1.D025:.4f}–{a1.D975:.4f}',f'{b1.D50:.4f}'])
table(516,rows,[54,153,235,329,446],21)
para(705,'¹ Median of the fitted coplanar floors. Asterisks mark solar-mass hosts. The last column doubles astrometric errors before robust weighting. Only 42% of HD 24040 draws retain both planets in the mass and axis window.',8.8)
c.showPage()
page(3,'Which assumptions change the result?','Estimated percentage of true giant pairs with D at or below the Jupiter–Saturn value')
tab=[['Model','192 stars','95% interval','489 stars','95% interval']]
for key,label in [('reference','Reference'),('flat','Favor close alignment'),('tilted','Favor larger tilts'),('ignore_poles','Ignore pole proxy'),('tight','10% period tolerance'),('light','Favor lower masses'),('heavy','Favor higher masses'),('e84','Upper eccentricity test')]:
 a1=rank('solar',key);b1=rank('all',key)
 tab.append([label,fmt(a1),interval(a1),fmt(b1),interval(b1)])
table(136,tab,[54,214,290,390,460],23)
para(366,'The full sample includes the solar-mass subset. The upper eccentricity test shifts available floating-fit eccentricities to their 84th percentiles together. The two alternative tilt priors give 70% and 5% mean weight to the 0–1.25° bin instead of one third.',9.9)
hd(436,'HD 141399 determines much of the low-deficit tail')
para(459,'At the adopted orbital medians HD 141399 has a floor of 0.00108. A tilt of just over 2° would raise its deficit above Jupiter–Saturn. The other two solar-mass detections already exceed the threshold at zero tilt. Moving only HD 141399 into the next floor bin reduces the rank estimate to 1.3%. Omitting it gives 1.8%. These are sensitivity tests.',10)
para(547,'A separate two-Keplerian fit lets eccentricities and orbital poles vary together. About 56% of its HD 141399 draws have a floor below the solar threshold. Only about 0.7% have full D that low under independent isotropic poles. The posterior median D triples when we double the astrometric uncertainties. This sensitivity limits interpretation of a single system.',10)
hd(648,'Why the two comparisons differ')
para(670,'The fits on page 2 assume independent isotropic poles, which can inflate D for poorly constrained nodes. The population model learns weights for three tilt ranges and includes systems hidden by incomplete recovery. Its rank cannot be obtained by averaging the seven individual posteriors.',10)
c.showPage()
page(4,'From detections to the intrinsic fraction','1,126,656 simulations on 489 CLS observing schedules, with separate results for 192 solar-mass stars')
hd(149,'Forward model')
para(171,'After removing HD 33636, 443 targets have no qualifying match, 39 show one and seven show two. We reuse the observation model described on pages 6 and 11. The extended blind search runs to 15 au. We inject 128 realizations in each of 18 groups per star, including noise and Jupiter–Saturn controls.',10)
para(245,'Four floor bins end at 0.001301, 0.005, 0.03 and 1. Within each bin we draw log-uniform masses and axes, truncated beta eccentricities, and noncrossing, Hill-separated pairs. The three mutual inclination components are uniform in angle from 0–1.25° and 1.25–20°, and uniform in cosine above 20°. The first pole is isotropic.',10)
para(320,'Each star has a 17-by-13 matrix mapping no planet, singles and pairs to observed classes. It includes lost companions and the noisy 30° pole indicator. Matched masses and eccentricities are treated as known in recovery. We integrate the full D distribution of each latent class over inclination using all injections, including missed systems.',10)
hd(402,'Population inference and simulation checks')
para(424,'The priors and categorical updates follow page 8, with the four floor bins replacing the j–e classes. Six chains retain 1,350 draws each. Among solar-mass pairs the inferred share below the solar threshold would be 19.9% if only the coplanar floor counted. Including the inclinations gives 8.1%. For one- and two-planet hosts combined the estimate is 6.3%.',10)
para(510,'We tested 200 mock surveys using disjoint calibration and test draws. With true cold fractions of 1.82% and 21.27%, median estimates were 1.00% and 13.32%. The 95% intervals covered the truth in 100 and 91 of 100 surveys respectively. The model can underestimate the cold fraction. These tests do not validate the assumed population shapes.',10)
para(597,'Adaptive follow-up, catalogue selection, additional undetected planets, mass and eccentricity errors and long-term stability remain limitations. The rank is conditional on the stated survey and orbital model. Pages 5–12 preserve the earlier studies and their distinct orbital windows.',9.9)
hd(674,'Data and reproducibility')
for xx,ss,url in [(46,'JPL elements','https://ssd.jpl.nasa.gov/planets/approx_pos.html'),(165,'JPL masses','https://ssd.jpl.nasa.gov/astro_par.html'),(281,'Normalized AMD','https://arxiv.org/abs/2003.05366'),(428,'Code and tables','https://github.com/phillippro/Gaia-DR4/tree/main/gold/angular-momentum/amd')]:
 txt(xx,706,ss+' ↗',9,'B',teal);c.linkURL(url,(xx,88,xx+112,108))
c.showPage()
