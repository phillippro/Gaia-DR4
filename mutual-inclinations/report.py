from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from scipy.stats import f
file='Gaia_DR4_Mutual_Inclinations.pdf'
c=Canvas(file,pagesize=(595,842));c.setTitle('Does inner planet mass predict orbital alignment?')
ink='#152F46';teal='#00766F';gray='#486074';orange='#BB512D'
def label(x,y,t,z=10,col=ink,font='Helvetica'):
 c.setFillColor(HexColor(col));c.setFont(font,z);c.drawString(x,y,t)
def box(x,y,w,h,color):
 c.setFillColor(HexColor(color));c.rect(x,y,w,h,stroke=0,fill=1)
def page(i,topic,title):
 global y
 if i>1:print(y);c.showPage()
 label(46,799,'GAIA DR4    /    PLANETARY ARCHITECTURE',9,teal,'Helvetica-Bold');label(406,799,topic,9,gray);box(46,784,503,1,teal)
 label(46,740,title,25,ink,'Times-Bold');y=710
 box(46,49,503,1,'#C6D9DD');label(46,30,'RESEARCH PLAN     /     17 DECEMBER 2026',8,gray);label(510,30,'0%d   /   04'%i,9,teal)
def p(t,z=11,col=ink):
 global y
 a=Paragraph(t,ParagraphStyle('p',fontName='Helvetica',fontSize=z,leading=z*1.41,textColor=HexColor(col)));h=a.wrap(500,700)[1];a.drawOn(c,46,y-h);y-=h+11
def h(t):
 global y
 y-=17;label(46,y,t,15,teal,'Helvetica-Bold');y-=10
def table(rows,xs):
 global y
 for j,row in enumerate(rows):
  y-=24;box(46,y,503,24,ink if not j else ['#F3F7F9','#E6F1F1'][j%2])
  for x,t in zip(xs,row.split('|')):label(x,y+8,t,9.5,'#FFFFFF' if not j else ink,'Helvetica-Bold' if not j else 'Helvetica')
 y-=13
page(1,'01    /    SCIENCE CASE','Does inner planet mass predict orbital alignment?')
p('<b>Gaia DR4 can test the mass dependence, but the published results do not yet establish it.</b> The most informative comparison is between small planets and giants at similar orbital periods and observed multiplicities. Three tilted hot Jupiters make a single narrow distribution for all inner giants less plausible.',12)
h('What the original result establishes')
p('Xiao et al. [1] selected 19 of 35 systems. The innermost transiting planet defined each group. The 12 below 0.3 Jupiter masses included seven super-Earths and five Neptune- or Saturn-mass planets. The other seven were giants. Calling this a pure super-Earth comparison would change the question.')
for j,(name,lo,mid,hi) in enumerate([('Small planets',15,18.1,21.6),('Giants',2.4,6.7,12.5),('All systems',13.2,15.8,18.6)]):
 y-=25;col=[teal,orange,gray][j];label(46,y,name,10,ink,'Helvetica-Bold');box(151+lo*12,y+3,(hi-lo)*12,2,col);c.circle(151+mid*12,y+4,4,fill=1,stroke=0);label(448,y,'%g°  [%g, %g]'%(mid,lo,hi),10,col)
y-=22
for v in range(0,26,5):label(148+v*12,y,str(v)+'°',9,gray)
y-=12
p('Rayleigh widths and reported uncertainty intervals from [1], Fig. 2. Each width describes a population of orbital planes. It is not the measured tilt of an individual system.',9.5,gray)
p('The posterior probability that giants have a narrower distribution was 95.2% under the two-width model. The evidence comparison gave little reason to prefer two widths over one. These answer different questions and both should be reported again.')
h('What the first DR4 studies change')
p('<b>Masuda [2]</b> inferred a width of 15° (12°–20°) for 13 systems using a von Mises–Fisher model. This agrees broadly with the lower-mass result. The sample overlaps with [1], and the two width definitions agree only approximately at small angles.')
p('<b>Dai, Wang &amp; Li [3]</b> found large minimum tilts only among hot singles in their 21 systems. WASP-81, WASP-34 and WASP-67 have reported minima of 21°, 28° and 28°. Warm planets and compact multis were consistent with alignment. Unknown nodes can still hide substantial tilts.')
p('<b>First decision.</b> Reproduce the original split, then ask whether mass improves predictions once period and multiplicity are included. Keep newly identified hosts separate for an external check.',11,teal)
page(2,'02    /    TARGET SELECTION','A working list of 49 host names')
p('Comparing Table A1 of [1], Table 1 of [2] and Figure 1 of [3] yields 49 distinct names after normalizing spacing and identifying HD 39091 as pi Men. This is a literature inventory. Gaia source IDs, aliases, candidate status and common eligibility still need verification.')
table(['Published list|Hosts|Already in [1]|Added to running list','Xiao et al. parent sample [1]|35|35|35 starting hosts','Dai et al. statistical sample [3]|21|11|10 additional hosts','Masuda sample [2]|13|6|4 additional hosts'],[54,256,320,416])
p('Six hosts appear in both DR4 studies, including three in all lists (HD 50554, Kepler-94 and WASP-132). The two DR4 studies therefore contribute 28 distinct names between them. Count each host once and retain the provenance of every observation.',10,gray)
h('The 14 names outside the original parent list')
p('<b>Both DR4 studies (3)</b> &nbsp; TOI-5614, TIC 390586021 and TOI-1260.<br/><b>Dai et al. only (7)</b> &nbsp; WASP-34, WASP-67, TOI-778, K2-232, TOI-677, TOI-2180 and TOI-1130.<br/><b>Masuda only (4)</b> &nbsp; K2-284, TOI-1533, TOI-929 and TOI-756.')
h('First systems to refit')
p('<b>WASP-81, WASP-34 and WASP-67.</b> WASP-81 connects the original parent list to the new hot-Jupiter results. Refit all three with the same noise model. Measure how much the mass contrast moves when each host is removed, and when all three are withheld.')
p('<b>TOI-2295, TOI-2537, TOI-677 and TOI-2180.</b> Use the warm giants to check whether the low projected tilts survive uniform fitting. Match them to smaller planets by period before interpreting the difference as a mass effect.')
p('<b>Bright hosts.</b> Dai et al. excluded pi Men, 55 Cnc, HD 219134 and HD 136352 over error calibration [3]. Treat these as a separate validation set. HD 136352 is outside the 49-name inventory. Compare Hipparcos and RV predictions with held-out Gaia observations.')
h('Reproduce the selection before expanding it')
p('For [1], require an RV-confirmed outer companion with period above 400 days, minimum mass above 0.3 Jupiter masses, minimum predicted signal above 0.02 mas and distance within 500 pc. Reproduce the inclination uncertainty cut below 35° only for replication. Track the two original inner candidates, HD 50554 and HIP 54597, separately and verify their current status.')
page(3,'03    /    INFERENCE','From epoch measurements to a mass test')
h('1    Build one orbital likelihood per host')
p('Cross-match by propagated coordinates and source identifiers. Record transit ephemerides, impact parameters, mass posteriors, RV instruments, Gaia solution type, imaging constraints and the reason for every exclusion. Keep observed singles distinct from systems known to be intrinsically single.')
p('Fit position, proper motion, parallax and Keplerian reflex motion to the along-scan data. Share orbital elements with RVs and include instrument offsets, jitter and known additional companions. Use Hipparcos intermediate data where available. Model photocentre motion for luminous companions and test sensitivity to correlated residuals within each Gaia transit.')
p('<b>Avoid duplicate information.</b> Use a Gaia catalogue orbit as a diagnostic when fitting the same epochs. Do not multiply the two likelihoods. For partial arcs, inspect period, mass and inclination degeneracies. Retain weak constraints through their likelihoods and flag prior-dominated solutions.')
h('2    Integrate over the unmeasured inner node')
p('Let I denote the mutual inclination between the two orbital angular momentum vectors. The transit constrains the inner inclination but usually leaves the longitude of its ascending node unknown.')
box(46,y-36,503,36,'#E6F1F1');label(77,y-23,'cos I = cos i(in) cos i(out) + sin i(in) sin i(out) cos (difference in nodes)',12,ink,'Times-Italic');y-=48
p('Draw the inner inclination from its transit posterior, retaining the reflection ambiguity. Draw a tilt from the population law and a uniform azimuth around the inner pole. Rotate into the observer frame and evaluate the outer-orbit likelihood. Explicitly test prograde versus folded plane conventions. A small projected offset alone cannot establish coplanarity.')
h('3    Compare models on the same hosts')
p('<b>Replication.</b> Fit a common Rayleigh width and two widths split at 0.3 Jupiter masses. Report their ratio, credible interval, ordering probability and log evidence difference. Repeat with a spherical distribution and vary the scale prior.')
p('<b>Adjusted test.</b> Model log width with log inner period and observed multiplicity, then add a giant indicator. Its exponentiated coefficient gives the adjusted giant-to-small width ratio. Propagate mass uncertainty across the boundary. Compare predictive accuracy by leaving out one host at a time.')
p('<b>Secondary tests.</b> Add outer eccentricity separately because it may trace dynamical excitation [2]. Test continuous mass, a 10-day period split and a broadly tilted component only where the data support them. If masses and periods scarcely overlap, report that the effects cannot be separated.')
page(4,'04    /    FEASIBILITY','How much information is enough?')
p('The 49 names are a starting point. Statistical power depends on the number of usable giants and small planets, the precision of their inclinations and the overlap in orbital periods. The following calculation shows how quickly the required sample grows as the contrast shrinks.')
h('Idealized power for a pre-specified directional test')
rows=['True widths|80% power, exact|80% power, 5° error|Power at 12 + 7, 5° error']
for b in (7,10,12,15):
 def power(n,m,e):
  return f.sf(f.isf(.05,n,m)*(b*b+e*e)/(324+e*e),n,m)
 rows.append('18° vs %d°|%d per group|%d per group|%.0f%%'%(b,*[next(n for n in range(2,1000) if power(n,n,e)>=.8) for e in [0,5]],power(12,7,5)*100))
table(rows,[54,156,279,410]);print(rows)
p('Planning calculation for this report. Assume independent, zero-mean Gaussian projected offsets, known zero centre and identical Gaussian errors. Compare the ratio of mean squared offsets with the upper 5% critical value of an F distribution with group sizes as degrees of freedom. “Exact” assumes zero measurement error. This measures frequentist detection power, not Bayesian evidence or DR4 yield.',9.7,gray)
h('Replace the idealization with an injection study')
p('Start from the full transiting-host search list, including non-detections. Inject common-width and mass-dependent populations into the actual scan times and RV schedules. Include a period-only scenario to measure how often it mimics a mass trend. Apply the same orbit search, vetting and precision cuts. Estimate recovery by mass, period, inclination, eccentricity, brightness and distance.')
p('Normalize each selected-sample likelihood by its model-dependent inclusion probability. Treat RV-selected and astrometry-selected hosts separately. Where historical targeting is unknown, restrict conclusions to the observed cohort and vary plausible selection assumptions.')
h('Proposed six-week pilot')
p('<b>Weeks 1–2</b> &nbsp; Reconcile IDs, validate candidates, recover the original 19 and tabulate mass by period and multiplicity. <b>Weeks 3–4</b> &nbsp; Refit the priority targets, audit calibration and release per-host posterior samples with their interim priors. <b>Weeks 5–6</b> &nbsp; Run injections, compare models and report the adjusted width ratio with and without the influential hot Jupiters.')
h('Sources and data provenance')
for t,u in [('1    Xiao et al. (2026)   /   ApJL 1009, L6   /   Fig. 2 and Table A1','https://doi.org/10.3847/2041-8213/aea15e'),('2    Masuda (2026)   /   Cold Jupiters and inner super-Earths   /   arXiv:2612.07913','https://arxiv.org/abs/2612.07913'),('3    Dai, Wang & Li (2026)   /   Inner–outer orbital alignment   /   arXiv:2612.10883','https://arxiv.org/abs/2612.10883')]:
 y-=14;label(46,y,t,9.5,teal);c.linkURL(u,(46,y-2,535,y+10))
print(y);c.save()
