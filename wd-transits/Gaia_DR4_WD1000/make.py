from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import simpleSplit
from reportlab.lib.colors import HexColor
from scipy.stats import binom
import math as m
for f,n in [('R','Sans'),('B','Sans-Bold'),('S','Serif')]: fm.registerFont(TTFont(f,'/usr/share/fonts/truetype/dejavu/DejaVu'+n+'.ttf'))
c=canvas.Canvas('Gaia_DR4_WD_Transits_Tianyu.pdf',pagesize=(595,842))
c.setTitle('Searching for Earth-sized Planets Transiting White Dwarfs | Gaia DR4 and Tianyu')
ink='#102D46';teal='#006F72';grey='#486175';orange='#B34B16';pale='#E7F4F2'
def t(x,y,s,z=10,f='R',col=ink):
 c.setFillColor(HexColor(col));c.setFont(f,z);c.drawString(x,842-y,s)
 if x+fm.stringWidth(s,f,z)>553:print('wide',s)
def box(x,y,w,h,col):c.setFillColor(HexColor(col));c.rect(x,842-y-h,w,h,fill=1,stroke=0)
def start(i,k,title):
 global y
 c.bookmarkPage(str(i));c.addOutlineEntry(title,str(i));t(45,38,'GAIA DR4    /    WHITE DWARF TRANSITS',9,'B',teal);t(440,38,'19 DEC 2026',9,'B',grey);box(45,51,505,1,teal)
 t(45,82,'%02d    /    '%i+k.upper(),10,'B',orange);t(45,119,title,23,'S');y=149
def end(i):
 print(i,y);box(45,789,505,1,'#C3D5DA');t(45,810,'TIANYU    /    STUDENT RESEARCH GUIDE',8,'B',grey);t(510,810,'%02d / 06'%i,9,'B',teal);c.showPage()
def p(s,z=10.6,col=ink):
 global y
 for l in simpleSplit(s,'R',z,503):t(45,y,l,z,'R',col);y+=z*1.48
 y+=8
def h(s):
 global y
 y+=8;t(45,y,s,13,'B',teal);y+=22
def note(s):
 global y
 lines=simpleSplit(s,'B',10,475);box(45,y-12,505,len(lines)*15+16,pale);box(45,y-12,3,len(lines)*15+16,teal)
 for l in lines:t(58,y+5,l,10,'B',teal);y+=15
 y+=21
def table(rows,width):
 global y
 for i,row in enumerate(rows):
  f='B' if not i else 'R';a=[simpleSplit(v,f,9.4,w-14) for v,w in zip(row,width)];ht=13*max(map(len,a))+12
  box(45,y-11,505,ht,ink if not i else ('#F0F5F7' if i%2 else '#E5EEF1'));x=45
  for ls,w in zip(a,width):
   for j,l in enumerate(ls):t(x+7,y+4+13*j,l,9.4,f,'#FFFFFF' if not i else ink)
   x+=w
  y+=ht
 y+=13
start(1,'Research proposal','Earth-sized planets around white dwarfs')
t(45,150,'A transit search with Gaia DR4 and Tianyu follow-up',15,'B',teal);y=187
p('Can a single, well-measured dip in Gaia photometry lead to a repeatable white dwarf transit? Start with individual visits, test the signal across detectors, and use independent observations to establish recurrence. The primary science goal is to measure sensitivity to intact planets with radii of 0.5–2 Earth radii and periods of 4 hours to 10 days.')
note('This is a research plan with analytic estimates. No DR4 catalogue cross-match, light-curve search or injection campaign has been performed for this report.')
h('What the published counts establish')
table([['Sample','Reported result','Interpretation'],['DR4 transit analysis [1]','436 known-planet sources, 355 previous candidates and 362 retained new candidates','These are survey-wide groups. The paper gives no separate count for white dwarf hosts.'],['DR4 astrometry [2]','14 candidate white dwarf systems','Count these separately. An astrometric orbit does not establish a transit.'],['WD 1856+534 b [3, 4]','A TESS discovery with planetary status supported by JWST','Use this grazing giant to test timing and dilution. Its depth is a poor template for smaller planets.']],[135,172,198])
h('Two results worth publishing')
p('A repeated eclipse with a consistent ephemeris and a secure host would justify detailed companion modelling. For a single dip, report the event time, flux loss and competing explanations. The depth alone cannot establish a planetary mass.')
p('If no planet survives validation, report the effective number of stars searched in each radius and period bin. A calibrated null result constrains occurrence only where the survey had a realistic chance of finding a planet.')
h('First milestone')
p('Build a reproducible ledger of catalogue matches, then inspect a pilot sample of 1,000 white dwarfs. Keep both the clean events and the rejected examples so a second researcher can reproduce every decision.',10.4,grey)
end(1)
start(2,'Feasibility','What can 70 Gaia visits capture?')
p('Assume a circular orbit around a 0.60 solar-mass white dwarf of radius 0.012 solar radii. For a central transit, define q = (R★ + Rp) / a, with a³ = GM★P² / (4π²). The first-to-fourth contact duration is T₁₄ = (P / π) arcsin(q). For isotropic orbits the transit probability is q.')
a=(1.3271244e11*.6*(86400/2/m.pi)**2)**(1/3);R=8348.4
rows=[['Body size','Radius (km)','Peak loss','T₁₄ (min)','P(≥1 hit)','P(≥3 hits)']]
for n,r in [('Moon',1737),('Mars',3390),('Earth',6371),('Neptune',24622),('Jupiter',69911)]:
 d=m.asin((R+r)/a)/m.pi
 rows.append([n,f'{r:,}',f'{min(1,(r/R)**2):.1%}',f'{1440*d:.2f}',f'{binom.sf(0,70,d):.2%}',f'{binom.sf(2,70,d):.4%}'])
table(rows,[101,87,77,82,77,81])
p('One-day orbit, uniform stellar disc and instantaneous visits. Peak loss assumes full overlap of the smaller disc. A hit includes partial ingress or egress, even if the signal would be too weak to measure.',9.3,grey)
h('Sampling probability for a central Earth-sized transit')
x0=92;Y=y+150
for j,label in enumerate(['100%','10%','1%','0.1%','0.01%','0.001%','0.0001%']):
 yy=Y-140+23*j;box(x0,yy,437,.55,'#C6D7DF');t(45,yy+3,label,8,'R',grey)
for i,label in enumerate(['0.25','0.5','1','2','4','8']):t(x0+87*i-5,Y+14,label,8.5)
for k,col in enumerate([teal,orange,ink]):
 path=c.beginPath()
 for i in range(201):
  P=.25*2**(i/40);d=m.asin((R+6371)/(a*P**(2/3)))/m.pi;v=binom.sf(k,70,d)
  (path.lineTo if i else path.moveTo)(x0+435*i/200,842-(Y-140-23*m.log10(v)))
 c.setLineWidth(2);c.setStrokeColor(HexColor(col));c.drawPath(path);t(55+k*94,Y+36,['≥1 hit','≥2 hits','≥3 hits'][k],9,'B',col)
t(390,Y+36,'Orbital period (days)',9,'B',grey);y=Y+65
p('For N independent random visits the hit count follows Binomial(N, T₁₄ / P). At one day the duration is 2.73 minutes. The probabilities for at least one, two and three hits are 12.45%, 0.798% and 0.0340%. The ratio of about 366 compares sampling opportunities only.')
note('Only 0.596% of randomly oriented one-day Earth analogues transit. Even assigning all transits the central duration gives about 7.4 sampled systems per 10,000 hosts if every host has such a planet. Real recovery requires the actual visit times.')
end(2)
start(3,'Catalogue audit','Count the hosts before searching')
p('Begin with two distinct questions. How many published transit sources coincide with a credible white dwarf? How many additional white dwarfs have isolated dips in their epoch data? Use the full white dwarf list as the denominator for the second question.')
h('01   Define the parent sample')
p('Start from the Gentile Fusillo et al. EDR3 catalogue [5]. Use P_WD ≥ 0.90 for a provisional high-purity sample and track spectroscopically confirmed exceptions separately. Propagate positions to a common epoch using proper motions. Retain all plausible DR4 matches, inspect splits and blends, and keep ambiguous matches outside the primary sample.')
p('Check absolute G magnitude against BP−RP, parallax quality and available spectra. Mark unresolved binaries and pulsators. Stratify the pilot by magnitude, sky position and visit count. Record missing time series so that the selection function can be reconstructed.')
h('02   Export the DR4 transit table [1, 6]')
code=['SELECT source_id, transit_period, transit_reference_time,','       transit_depth, transit_duration, num_in_transit','FROM gaiadr4.vari_planetary_transit']
box(45,y-12,505,69,ink)
for i,l in enumerate(code):t(56,y+6+16*i,l,10.5,'Courier','#FFFFFF')
y+=79
p('Join locally on verified DR4 source_id values stored as 64-bit integers. The catalogue reports period and duration in days and depth in mmag. For positive dimming D in mmag, fractional flux loss is 1 − 10^(−0.0004 D). Verify the reference epoch and time scale before folding. Group in-transit observations by physical event.')
h('03   Reconcile the counts')
table([['Data product','Required check'],['gaia_exoplanet_candidates','Separate photometric, astrometric and RV entries. Deduplicate hosts and keep competing orbital solutions.'],['Eclipsing-binary classifications','Inspect deep or sharp eclipses that could have missed the planet classifier. Search for secondary eclipses.'],['epoch_photometry and epoch_photometry_ccd [7]','Retrieve visit photometry and individual G measurements. Record unavailable products separately from visits with constant flux.']],[185,320])
p('Deliver a count table with raw rows, distinct hosts, secure matches, ambiguous associations and independently confirmed planets. Save the query, access date, catalogue versions and rejection codes.',10,grey)
end(3)
start(4,'Event search','How to vet a single deep dip')
p('Work in flux units. Preserve the original flags and keep a second copy of points rejected by standard variability filters. A genuine deep dip can look like an outlier. Estimate a robust baseline F₀ from the other visits after checking for slower trends and calibration changes.')
note('For visit i, use depth dᵢ = 1 − Fᵢ / F₀ and score Zᵢ = (F₀ − Fᵢ) / √(σᵢ² + σ₀² + s²). Here σ₀ measures baseline uncertainty and s is excess scatter in flux units beyond the quoted errors. Estimate s using comparable quiet visits.')
h('Initial triggers and their limitations')
p('Start with d ≥ 5% and Z ≥ 5. Retain a parallel high-significance search below 5% for bright stars. The primary cut misses even a central lunar transit in the example on page 2. Tune both branches using control data, then freeze the thresholds before evaluating the held-out sample.')
table([['Check','Evidence to inspect','Decision'],['Within a visit','Plot sky mapper and astrometric-field CCD fluxes against time. Inspect processing flags and missing samples [7].','Model a common dip or a resolved edge. One discrepant CCD warrants a separate artifact review.'],['Colour and timing','Compare G, BP and RP at their own exposure times. Allow for different noise, dilution and ingress.','A non-detection in a noisy band is inconclusive. Test whether a transit model predicts all three bands.'],['Nearby sources','Inspect images, scan angle, window overlap, image motion and common residuals in field stars.','Flag a likely blend if losses recur at a particular orientation or track a neighbour.'],['Astrophysical alternatives','Search for secondary eclipses, alternating depths, pulsations and changing asymmetric dips [8].','Fit binary and debris alternatives. Retain irregular events in a separate debris sample.']],[109,198,198])
h('Assign a status that reflects the evidence')
p('A single credible dip earns follow-up priority when it survives detector and host checks. Two events define period aliases. For three or more events fit all timings jointly and compare the best period with harmonics. Require an independent repeat and companion constraints before claiming a planet.')
p('For each survivor, archive a full light curve, a CCD-level zoom, a finding chart, the control comparison and a dated decision by two reviewers. Keep rejected events for false-alarm calibration.',10,grey)
end(4)
start(5,'Follow-up strategy','From sparse events to a Tianyu visit')
p('Use WD 1856+534 b as a timing check [3, 4]. Propagate the published ephemeris to the Gaia visits and count expected overlaps before assessing recovery. If no useful visit intersects a transit, use synthetic events in the actual sampling as the positive control.')
h('Build a period distribution')
p('Convert all timestamps to a common barycentric standard, such as BJD_TDB, after checking each archive’s time origin and corrections. Treat the Gaia measurement as a time inside a possible eclipse. Allow an unknown offset from the midpoint and integrate over the exposure.')
p('For two midpoint estimates separated by Δt, enumerate P = Δt / n for all positive integers n in the search range. Weight each alias by the full light curve, including well-measured visits where it predicts an absent dip. Search archival TESS pixels, ZTF and ATLAS measurements for independent evidence, accounting for crowding and exposure smearing.')
note('Worked example. Two events 3.60 days apart allow 3.60, 1.80, 1.20 and 0.90 days, among other periods. A clean observation at +1.80 days disfavors the 1.80- and 0.90-day solutions if their predicted dips were detectable. It leaves 3.60 and 1.20 days viable.')
h('Allocate observing time by expected information')
table([['Situation','Observing decision'],['One secure dip','Prioritize stars in fields already monitored at high cadence. One event rarely supports a narrow prediction. Estimate the probability of a repeat during each feasible block.'],['Several plausible periods','Choose a block where high-weight aliases predict different outcomes. Include timing uncertainty, visibility, weather and the measured detection efficiency.'],['Coherent ephemeris','Propagate timing covariance. For cycle E use Var(T) = Var(T₀) + E² Var(P) + 2E Cov(T₀,P). Cover the timing interval plus ingress, egress and baseline on both sides.']],[140,365])
h('Tianyu observing recipe [9]')
p('Test 10-second bins from short exposures against 20- and 30-second bins on comparison stars of similar brightness. A 164-second event spans about 16 ten-second bins. Aim for 20 minutes of baseline on each side when feasible. Save the original frames, clock checks, seeing, centroid and sky measurements. Request a second longitude for high-value aliases.',10.4)
end(5)
start(6,'Population inference','Measure what the search could miss')
p('Inject synthetic transits into real time series before detrending or clipping [10]. Sample period and radius on a logarithmic grid, draw orbital phase uniformly, and draw impact parameter uniformly from 0 to 1 + Rp/R★ conditional on transit. Exclude physically disrupted orbits under an explicit density model and report the excluded region.')
p('Use finite-disc overlap, limb darkening, exposure integration and dilution. Draw stellar parameters from their uncertainties. Re-run the complete selection and blind review. Flux injections cannot measure windows lost before publication. Quantify that limitation separately.')
h('Track three recovery rates')
p('Report the fraction with a detected event, a correct period and a validated companion separately. Match event times to injected contact intervals and list period aliases separately. Use independent quiet stars, sign-reversed residuals and known binaries to measure false alarms. Estimate uncertainty by resampling whole stars.')
note('For each bin let εᵢ be recovery conditional on transit and qᵢ the geometric probability. Then N_eff = Σ qᵢ εᵢ. With zero detections solve Π(1 − f qᵢ εᵢ) = 0.05 for a one-sided 95% upper limit. The rare-event estimate is 3 / N_eff. If no solution exists for f ≤ 1, report no useful bound.')
p('This assumes independent hosts, at most one planet per bin and negligible contamination. Average q × ε jointly over each bin. Include follow-up completeness if counting confirmed planets. Model unresolved candidates explicitly before using a null result.',10)
h('Suggested first six weeks')
p('Weeks 1–2: deliver the host ledger and data-access audit. Weeks 3–4: complete pilot vetting and freeze the cuts. Weeks 5–6: release recovery maps, candidate dossiers and ranked observing windows. Expand only after measuring the false-alarm workload.',10)
h('Selected literature and data links')
refs=[('Binnenfeld et al. (2026) · Gaia DR4 transit selection and counts','2612.03385'),('Gaia Collaboration, Sozzetti et al. (2026) · Exoplanet catalogue, white dwarf sample','https://exoplanetarchive.ipac.caltech.edu/docs/DR4-DPACP-292-The_Exoplanet_Candidate_Catalogue.pdf'),('Vanderburg et al. (2020) · Discovery of WD 1856+534 b','https://doi.org/10.1038/s41586-020-2713-y'),('Limbach et al. (2025) · JWST thermal emission and confirmation','2504.16982'),('Gentile Fusillo et al. (2021) · Gaia EDR3 white dwarf catalogue','2106.07669'),('Gaia@AIP · DR4 planetary transit columns and units','https://gaia.aip.de/metadata/gaiadr4/vari_planetary_transit/'),('ESA · DR4 CCD photometry validation, §19.9.4','https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9val/sec_cu9val_phot/ssec_cu9val_eppccd.html'),('Searching for Massive Remnant Planetary System Hosts (2026) · Debris transits','2609.22033'),('Tianyu survey design (2024) · Short exposures and cadence','2404.07149'),('van Sluijs & Van Eylen (2018) · K2 occurrence constraints','1711.09691')]
for i,(s,u) in enumerate(refs):
 t(45,y,'[%d]   '%(i+1)+s,9,'R',teal);c.linkURL(u if u.startswith('http') else 'https://arxiv.org/abs/'+u,(45,842-y-2,548,842-y+9),relative=0);y+=14
end(6);c.save()
