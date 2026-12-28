"""Render the December 2026 research note after running the numerical scripts."""
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
import pandas as pd,numpy as np
for f,suf in [('R',''),('B','-Bold')]:fm.registerFont(TTFont(f,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+suf+'.ttf'))
r=pd.read_csv('ranks.csv')
assert round(r.iloc[0]['median'],3)==.351 and r.iloc[0].hosts==26
c=canvas.Canvas('Solar_angular_momentum.pdf',pagesize=(600,800))
c.setTitle('How unusual is the Solar System? | Normalized AMD and giant-planet architecture')
ink='#142D44';teal='#006F73';rust='#B04C28';gray='#455D71';pale='#E9F4F3'
def txt(x,y,t,n=10,f='R',col=ink):
 c.setFont(f,n);c.setFillColor(HexColor(col));c.drawString(x,800-y,t)
 assert x+fm.stringWidth(t,f,n)<584,(t,x+fm.stringWidth(t,f,n))
def box(x,y,w,h,col):
 c.setFillColor(HexColor(col));c.rect(x,800-y-h,w,h,fill=1,stroke=0)
def para(y,t,n=10.4,w=508,x=46):
 line=''
 for s in t.split():
    if fm.stringWidth(line+' '+s,'R',n)>w:
        txt(x,y,line,n);line='';y+=n*1.47
    line+=(' ' if line else '')+s
 txt(x,y,line,n);return y+n*1.47
def hd(y,t):txt(46,y,t,13,'B',teal)
def page(i,t,k):
 txt(46,38,'GAIA DR4    /    PLANETARY SYSTEMS                                      RESEARCH NOTE     •     28 DEC 2026',9,'B',teal)
 box(46,50,508,1,teal);txt(46,88,t,21,'B');txt(46,112,k,10,'R',gray)
 box(46,752,508,1,'#BFCFD5');txt(46,773,'ANGULAR MOMENTUM     /     GAIA  +  HIPPARCOS  +  CALIFORNIA LEGACY SURVEY',8,'B',gray);txt(521,773,str(i)+' / 12',9,'B')
def table(y,rows,cols,h=25):
 for i,row in enumerate(rows):
    box(46,y,508,h,ink if i==0 else (pale if i%2 else '#F4F7F8'))
    for x,s in zip(cols,row):txt(x,y+h*.68,s,9.2,'B' if not i else 'R','white' if False else '#FFFFFF' if i==0 else ink)
    y+=h
exec(compile(open("amd/pages.py").read(),"amd/pages.py","exec"))
exec(compile(open("joint/pages.py").read(),"joint/pages.py","exec"))
page(9,'Original analysis • 1–8 au','Specific orbital angular momentum among giant-planet hosts of 0.90–1.10 solar masses')
box(46,136,508,91,pale);txt(60,179,'35th',30,'B',teal);txt(60,205,'percentile',12,'B',teal)
para(162,'About one third of comparable giant-planet systems fall below the Sun–Jupiter value. The 95% credible interval spans the 18th to 54th percentiles. This sample gives little evidence for an unusually low rank within 1–8 au.',10.3,360,176)
hd(260,'What the comparison measures')
para(282,'We sum the magnitudes of the specific orbital angular momenta of planets with 0.3 ≤ mass < 13 Jupiter masses and 1 ≤ semimajor axis < 8 au. Jupiter alone qualifies in the Solar System. The comparison is conditional on hosting at least one such planet. Stars without detections inform completeness and occurrence.')
hd(373,'From the observed sample to the inferred population')
for i,(lab,raw,lo,mid,hi) in enumerate([('Solar-mass hosts',7/26,.179,.351,.544),('Early RV coverage',3/17,.096,.265,.493),('All stellar masses',13/46,.209,.352,.499)]):
 y=410+35*i;txt(46,y+4,lab,10,'B')
 X=lambda a:202+400*a
 box(202,y,280,.6,'#C8D7DB');box(X(lo),y-1,400*(hi-lo),2.6,teal)
 for x,col in [(raw,rust),(mid,teal)]:c.setFillColor(HexColor(col));c.circle(X(x),800-y,4,fill=1,stroke=0)
 txt(493,y+4,'%.1f%%'%(mid*100),10,'B',teal)
for i in range(8):txt(195+40*i,505,str(i*10)+'%',8,'R',gray)
txt(46,531,'●  Observed share below Jupiter',9,'B',rust);txt(252,531,'●  Corrected median and 95% credible interval',9,'B',teal)
para(559,'Among 192 retained solar-mass stars, 26 have qualifying detections and seven fall below Jupiter (26.9%). Low-angular-momentum singles are harder to recover. Correcting for missed planets raises the estimated share to 35.1%.')
hd(636,'Why the earlier 4% figure differs')
para(659,'The earlier result ranked all eight planetary orbits against one orbit per Gaia NSS or OpenOrbit candidate. Here the parent sample, mass distribution, search and orbital range all change. Only the shift from 26.9% to 35.1% isolates the modeled correction in this sample. A percentile for the complete Solar System remains unresolved.')
c.showPage()
page(10,'What the observations can recover','752,640 realizations across 490 actual observing schedules, including noise controls')
hd(150,'One parent sample, three measurement series')
table(164,[['Sample','Stars','Gaia transits','Hipparcos scans','RVs'],['All matched targets','490','36,501','51,185','84,375'],['Main comparison','192','14,493','21,048','36,931']],[55,213,281,378,502])
para(263,'The archived California Legacy Survey (CLS) match retained 490 of 546 dwarf targets after identity checks and a minimum of 13 Gaia transits. Of 193 solar-mass stars, we removed HD 33636. The local fit gave 9.2 Jupiter masses, whereas Hubble astrometry found 142 ± 11 (Bean et al. 2007). Retaining the object gives the 34.1st percentile.')
hd(355,'Recovery depends on angular momentum and multiplicity')
table(369,[['Injected class','Missed','One low','One high','Two low','Two high'],['One below Jupiter','37.3%','62.7%','0','0','0'],['One above Jupiter','12.5%','0','87.5%','0','0'],['Pair below Jupiter','27.5%','43.6%','0','28.9%','0'],['Pair above Jupiter','7.9%','10.5%','37.4%','0','44.2%']],[55,204,275,346,421,487],23)
para(505,'Rows average over the 192 stars. Low and high refer to the sum for the planets injected (rows) or recovered (columns). Rounding affects totals. The inference uses a separate matrix for each star. Injected masses are treated as known after a period match.',9.7)
hd(576,'Would we recognize our own planets?')
para(599,'In 49,152 eight-planet trials on the solar-mass subset, the joint search matched Jupiter in 31,911 trials (64.9%) versus 29,477 (60.0%) with the RV screen. It matched Saturn in 285 (0.58%) and both in 68 (0.14%). The same nominal thresholds have different false-alarm rates.')
para(674,'We fixed the star at one solar mass and used approximate present-day masses, axes and eccentricities, a common isotropic pole and independent random phases and periapses. Saturn is near the 10 au search edge. The counts measure period matches, not full orbit or mass recovery.',9.8)
c.showPage()
page(11,'How the selection correction works','A forward model for the probability of each observed outcome on each star')
hd(148,'01    Define a common orbital window')
para(171,'For stellar mass M, mass ratio q, relative semimajor axis a and eccentricity e, the orbital angular momentum per unit pair mass is')
txt(70,223,'j = q (1 + q)⁻² × √[G M (1 + q) a (1 − e²)]',14,'B',teal)
para(249,'The Sun–Jupiter threshold is 9.680 × 10¹² m²/s. Adding pairwise j values approximates a coplanar scalar budget in the small-mass limit. Stellar spin, vector cancellations, brown dwarfs and planets outside the window are excluded. The rank describes the planetary contribution to the textbook diagram.')
hd(337,'02    Inject Keplerian signals into measured schedules')
para(359,'Each star contributes 256 noise controls, 512 single planets, 256 pairs, 256 Jupiter–Saturn pairs at its measured stellar mass and 256 eight-planet controls. We use log-uniform mass and a, eccentricities from Beta(0.867, 3.03) truncated at 0.75, random orbital phases and isotropic first poles. Pair tilts follow a 3° Rayleigh law. Ordered pairs must avoid crossing and exceed √12 mutual Hill radii. This is a geometric stability screen.')
para(462,'The joint fit projects out five astrometric parameters, frame offsets and spin, and accounts for perspective, RV offsets and jitter, trends and selected known signals. We flip signs of clipped post-fit residuals in 60-day blocks, add 0.25σ white noise and inject along-scan and RV displacements at the same phase. Nuisance terms and robust weights remain fixed.')
hd(564,'03    Search before matching to the injected periods')
para(586,'We subtract three successive circular fits with a shared frequency in the 0.85–10 au range. RV Δχ² must reach 22 and total improvement 55, capping astrometry at 45. Two discoveries require distinct peaks. After searching, we match periods within 15% to injected or catalogued signals.')
para(668,'We reuse published CLS ephemerides and archived joint fits, substituting local floating-orbit medians for 15 signals. The new search reproduced the earlier period flags on all 61 eligible signals. The final 26 solar-mass hosts comprise 23 singles and three doubles. No new signal is claimed.',9.8)
c.showPage()
page(12,'Uncertainty and limits of the rank','Model checks, alternative assumptions and the missing outer-planet census')
hd(146,'Population model')
para(167,'Five possible states describe no planet, a single below or above Jupiter, and a pair below or above it. We multiply the per-star probabilities of the observed classes after mapping population fractions through each response matrix. Independent uniform priors cover host fraction, pair fraction among hosts and the two below-threshold fractions. We combine the latter by multiplicity using 32,768 weighted Sobol points (effective size 1,667).',10)
table(255,[['Alternative','Stars','Hosts','Median','95% interval'],['Primary model','192','26','35.1%','17.9–54.4%'],['Mass weights m⁻⁰·⁵ / m⁺⁰·⁵','192','26','34.3 / 35.2%','See ranks.csv'],['10% period tolerance','192','26','34.5%','17.0–54.0%'],['RV screen, joint masses','192','26','36.0%','18.3–55.4%'],['All fitted masses at 16th percentile','192','26','39.4%','21.4–58.3%'],['Early bright subsample','140','17','26.5%','9.6–49.3%'],['All retained stellar masses','489','46','35.2%','20.9–49.9%']],[54,271,325,382,468],21)
para(444,'In 1,500 mock surveys with separate calibration and test injections, the 95% interval covered ranks of 15%, 35% and 55% in 95.2%, 96.8% and 95.4% of trials. Median estimates were 18.4%, 36.3% and 53.1%. These checks assume the same orbital population, 18% hosting and 20% pairs.',9.6)
hd(511,'Where the inference stops')
para(533,'The noise-only trigger rate was 0.83%. Eight of 164 comparison stars without qualifying CLS templates triggered. We omit unvetted peaks and assume correct catalogue associations. Adaptive RV follow-up, catalogue inclusion, residual stellar contamination, weak inclination constraints, mass errors and higher multiplicity are incompletely modeled. Reported intervals condition on these choices.',9.7)
para(612,'Using the eight-planet threshold of 1.573 × 10¹³ m²/s against the same truncated systems gives 48.6% (30.2–66.5%). That asymmetric test is diagnostic only. A full-system rank needs longer RV or imaging constraints on outer companions and a model for the unobserved population.',9.7)
txt(46,687,'DATA AND METHODS    /    Click a reference',8.5,'B',teal)
for x,y,t,url in [(46,708,'Rosenthal et al. • CLS','https://arxiv.org/abs/2105.11583'),(206,708,'Gaia DR4 • epoch data','https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html'),(382,708,'ESA • Hipparcos 2','https://www.cosmos.esa.int/web/hipparcos/hipparcos-2'),(46,727,'Bean et al. • HD 33636','https://arxiv.org/abs/0705.1861'),(206,727,'Joint input files and fits','https://github.com/phillippro/Gaia-DR4/tree/a9dba469a1894eb4ff2819ce8ba5788124538b30/gold/earth-jupiter'),(382,727,'Code and results','https://github.com/phillippro/Gaia-DR4/tree/main/gold/angular-momentum')]:
 txt(x,y,t,8.7,'R',teal);c.linkURL(url,(x,800-y-2,x+148,800-y+10))
c.showPage();c.save()
