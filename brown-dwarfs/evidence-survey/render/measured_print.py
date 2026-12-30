"""Pages covering the blind forecasts, measured-data searches and checks."""
from measured import physics,peaks,windows,periods
from evidence import load,f,get,one
from extension_print import L,U,R,ink,ocean,teal,mid,line,snow,amber,pct

def calendar(s):
    y=s.page('31   /   Forecasts and aliases','When the strongest peak is wrong',
        'With 16 visits, detecting motion can be much easier than measuring its period. A change of observing dates can resolve some of the ambiguity without adding more visits.')
    y=s.section(y+15,'Recovering a period between 60 and 650 days')
    y=s.para(y,'Inject a 0.4 Jupiter mass satellite, with period uniform in its logarithm. Allow a stellar planet, add 30 µas errors to each channel and search 10–1,000 days. Require a significant peak and a period within 10% of the injected value.')
    data=[['System','Original','Even, 3','Revised, 3','Revised, 4','4, stricter']]
    for hd in ('182488','206893','190406','33632','13724','19467'):
        q=windows(hd)
        data.append([q['three']['system']]+[pct(f(q[k],'right'))for k in ('three','span3','mix3','mix4')]+[pct(f(q['mix4'],'right14'))])
    y=s.table(y+11,[116,73,70,86,86,78],data,rh=21,highlight=(2,),emph=(4,))
    y=s.caption(y,'Numbers after each design indicate observing seasons. The last column controls the nominal false-alarm rate across 14 targets. Other columns use a nominal 1% per system. The denominator is eligible injections.')
    y=s.section(y+15,'A fourth season matters most for long periods')
    x=L+178
    for k,hd in enumerate(('182488','206893')):
        for i,p in enumerate(('171.4','800.0')):
            q=windows(hd,p)
            t=y+(2*k+i)*32+15
            s.txt(L,t,q['three']['system']+'  ·  '+str(float(p)).removesuffix('.0')+' d',9.4,'Strong',ink)
            a,b=f(q['three'],'right'),f(q['mix4'],'right')
            s.rect(x,t-11,220,6,snow);s.rect(x,t-11,220*a,6,mid)
            s.rect(x,t-3,220,6,snow);s.rect(x,t-3,220*b,6,ocean)
            s.txt(R,t,pct(a)+'  /  '+pct(b),9.1,'Strong',ocean,'right')
    y=s.caption(y+120,'Top bars show the original schedule. Lower bars show the revised four-season design. At 800 days all nine systems with sufficient eligible trials improve. At 171.4 days both examples do better with the revised three-season plan.')
    y=s.call(y+12,'Check the calibration before choosing dates',
        'With a separate position offset each season, correct recovery for HD 206893 in the 60–650 day test drops from 58.0% to 32.1% on the revised four-season schedule. A stable reference frame remains essential.')
    s.note(y+10,'Methods 117–118. Simulations use identical injections across calendars and fresh errors relative to the earlier blind search. The 5,418 candidate calendars were scored using template geometry. No telescope time is reserved.')

def peak(s):
    y=s.page('32   /   Existing relative positions','Which peaks survive a mass test?',
        'The strongest unrestricted peak in a blind satellite search occurs at 45.91 days on HD 72946. The sky ellipse would require a mass of 58.2 Jupiters in a system containing 69.0.')
    y=s.section(y+15,'What the measured positions permit')
    y=s.para(y,'For each target fit a projected circular trajectory on B after allowing the known wide orbit to adjust. Include the actual stellar transits and velocities. Repeat the full frequency search with the extra mass limited to 10% of B. The table allows a separate stellar signal at each trial period.')
    rows=[['System','Free days','Free mass','Cap','New days','Noise','A only']]
    for key in (11,7,15,8,10,3,12):
        r=peaks(key)
        rows.append([r['system']+(' old' if key==15 else ''),f"{f(r,'free_period'):.2f}",f"{f(r,'free_mass'):.1f}",f"{f(r,'cap'):.2f}",
              f"{f(r,'peak'):.1f}",pct(f(r,'noise_p'),2),pct(f(r,'A_tail'),2)])
    y=s.table(y+10,[115,66,76,50,69,65,68],rows,rh=20,highlight=(1,2),emph=(5,))
    y=s.caption(y,'Masses are in Jupiter units. Free masses beyond the total mass describe impossible fits. The last two columns give the chance of reaching the capped peak in 8,192 noise trials or the same trials with a random stellar planet added.')
    y=s.section(y+16,'HD 72946 illustrates two different failure modes')
    r=peaks(11)
    for i,(label,key) in enumerate([('Unrestricted maximum','free'),('At 45.91 d with mass cap','at_free'),('Capped maximum at 289 d','gain')]):
        t=y+i*27+14
        a=f(r,key)
        s.txt(L,t,label,9.6,'Body',ink)
        s.rect(L+180,t-9,270,10,snow)
        s.rect(L+180,t-9,270*a/23.,10,mid if i==0 else ocean)
        s.txt(R,t,f'{a:.2f}',9.5,'Strong',ink,'right')
    y=s.caption(y+79,'Improvement in χ². The 45.91-day peak has an unrestricted search probability of 0.85%, before accounting for other targets. The mass cap changes both the best period and the null distribution.')
    y=s.call(y+13,'A stellar planet can appear at a different frequency',
      'The capped HD 72946 peak is reached in 6.4% of the noise trials and 32.8% with a stellar planet. A fit for stellar motion at the test frequency can still miss an unrelated planet or one of its aliases.')
    s.note(y+9,'Methods 119 and 121. The 32 comparisons use 14 systems, two extra reductions and two treatments of A. No constrained maximum reaches the nominal single-target 1% threshold. The probabilities condition on the adopted covariance and local orbit.')

def limits(s):
    y=s.page('33   /   A physical planet on the star','The same orbit in sky and velocity',
        'At 600 days on HD 206893 B, a freely adjusted stellar ellipse allows a large satellite. The ellipse would predict a stellar velocity amplitude near 737 m/s. Its independent velocity fit uses just 8 m/s.')
    y=s.section(y+14,'Require one three-dimensional stellar orbit')
    y=s.para(y,'Allow any circular planet on A up to 13 Jupiter masses over 10–1,000 days. A given orientation predicts both displacement and velocity phase. Cover the gaps in stellar frequency with a bounded change in the measurement model.')
    data=[['B period','Revised','Original','No Gaia','No RV','2× errors','Omit one','Night']]
    for p in periods:
        data.append([str(p).removesuffix('.0')+' d']+[f"{f(physics(k,p),'upper'):.2f}"for k in (7,15,20,21,22,23,24)])
    y=s.table(y+11,[74,65,65,64,50,65,69,57],data,rh=21,highlight=(4,),emph=(1,))
    y=s.caption(y,'Pointwise 99% upper mass in Jupiter units. Compare the original reduction, no Gaia A astrometry, no stellar velocities, double all imaging errors, omit MJD 60127, or add 0.1 mas of shared GRAVITY noise within a night. Refit the outer system in each case.')
    y=s.section(y+14,'The effect of satellite eccentricity at 600 days')
    for i,e in enumerate((0.,.2,.4,.8)):
        r=one('host_shape_summary',period=600.,eA=0.,eB=e)
        t=y+14+i*26;a=f(r,'upper')
        s.txt(L,t,'Eccentricity '+f'{e:.1f}',9.6,'Body',ink)
        s.rect(L+130,t-9,320,10,snow)
        s.rect(L+130,t-9,320*a/2,10,ocean if e<.8 else amber)
        s.rule(L+290,t-13,L+290,t+4,ink,1.1)
        s.txt(R,t,f'{a:.2f}',9.6,'Strong',ink,'right')
    y=s.caption(y+102,'Each row keeps the stellar orbit circular. Take the weakest bound over eight phases for an eccentric satellite. The tick marks one Jupiter mass. The bottom result lies beyond the search range. Other eccentricities and phases can give different bounds.')
    y=s.call(y+13,'How to use the 0.80 result',
     'The circular ceiling on the revised positions is bracketed between 0.798 and 0.799 Jupiter masses. The original reduction gives 1.04. An eccentricity of 0.4 also admits one Jupiter mass in the revised fit. The narrow numerical bracket describes only the calculation.')
    s.note(y+10,'Methods 119 and 122–124. These are conditional limits at a specified satellite period with fixed noise, mass scale and local wide-orbit response. The two reductions share the same observations. Never combine their limits.')

def epsilon(s):
    y=s.page('34   /   Resolved brown dwarfs','Two possible hosts in ε Indi B',
        'The Gaia transits follow Ba and Bb separately. An image records their difference. If a satellite can orbit either component, the extra freedom changes what we can exclude.')
    y=s.section(y+14,'Conditional upper masses for a circular orbit')
    data=[['Period','Ba alone','Ba same','Ba grid','Bb alone','Bb same','Bb grid']]
    for p in (30.,60.,100.,130.,171.4,180.):
        row=[str(p).removesuffix('.0')+' d']
        for name in ('Ba','Bb'):
            a=one('host_indi',period=p,case='main',host=name)
            row.extend(f"{f(a,k):.2f}" for k in ('absent','same','union_mj'))
        data.append(row)
    y=s.table(y+3,[72,76,76,66,76,76,67],data,rh=21,emph=(3,6),highlight=(3,))
    y=s.caption(y,'Pointwise 99% ceilings in Jupiter masses. Each group names the body being tested. “Alone” adds no motion on the other dwarf. “Same” puts a second motion at the test period. “Grid” also allows the other period to range from 10 to 1,000 days on a frequency grid.')
    y=s.section(y+15,'What matters at 100 days?')
    data=[['Reduction','Ba alone','Ba grid','Bb alone','Bb grid']]
    for k,label in [('main','Adopted Gaia medians'),('weighted','Weighted Gaia positions'),('double','Double the image errors'),('withoutA','Omit primary parallax'),('Gaia','Omit relative images')]:
        row=[label]
        for h in ('Ba','Bb'):
            a=one('host_indi',period=100.,case=k,host=h)
            row.extend(f"{f(a,z):.2f}" for z in ('absent','union_mj'))
        data.append(row)
    y=s.table(y+2,[201,80,74,80,74],data,rh=20,highlight=(1,))
    y=s.caption(y,'The main solution combines 57 and 45 Gaia observations, 101 imaging coordinates and an independent distance constraint. Without absolute positions the same-period test has no independent coefficients on either dwarf.')
    y=s.call(y+12,'The earlier constraint and the two-host test answer different questions',
      'In the earlier model a 1–1.8 Jupiter mass satellite between 60 and 130 days was disfavored. The new comparison asks how large a particular circular motion can be when the other dwarf can also wobble. The second motion can hide some of the displacement.')
    s.note(y+10,'Methods 25, 28 and 120. Across twelve common cases the earlier calculation is reproduced to within 0.1%. Both reductions use eight identical input files. The interactive report includes all 380 comparisons.')


def examples(s):
    y=s.page('35   /   Interacting examples','One Jupiter mass at 600 days',
       'Could a satellite this massive remain unseen around HD 206893 B? Some eccentric configurations fit almost as well as the known system, including the separate spectra of B.')
    y=s.section(y+13,'Which observations agree with each orbit?')
    y=s.para(y,'Refit the wide system with both inner orbits in a five-body integration. The table gives changes in the fit score relative to the known system. Positive values favor the known system. Each row fixes a selected pair of inner orbits.')
    rows=[['Case','Ecc.','Images','A sky','A RV','Mass','B spectra','Total']]
    for j in (7,13,21,24,47,49):
        c=one('example_costs',job=j)
        rows.append([str(j),f"{f(c,'ecc'):.2f}"]+[
            ('0.00' if abs(f(c,k))<.005 else f"{f(c,k):+.2f}".replace('-','−'))for k in
            ('images','absolute','velocity','mass','spectrum','total')])
    y=s.table(y+9,[51,48,72,63,59,59,83,74],rows,rh=19.5,emph=(7,),highlight=(4,))
    y=s.caption(y,'All satellites have a 600-day period. The last column adds the observed change in χ² to the change in −2 log score for the KPIC difference and the 2025 HiRISE line profiles. The stellar mass has an external constraint. Rounding is independent.')
    y=s.section(y+14,'The best score has a dynamical caveat')
    y=s.para(y,'Ten selected examples score within +2 or better. Five pass a 100,000-year screen at both integration tolerances. Case 13 approaches 0.0058 au in one run. Only cases 21, 24, 47 and 49 keep all sampled pericentres above 0.01 au in both runs.')
    y=s.call(y+12,'Case 24 stays close to the observed fit',
        'A 5.66 Jupiter mass stellar planet at 191.44 days and an eccentric satellite together cost 0.41 units. Holding these particular inner orbits fixed, the planet alone costs 19.10 and the satellite alone costs 12.06. Other orbits can fit differently.')
    y=s.section(y+14,'An additional test using the orbit of c')
    y=s.para(y,'At the same instant, subtract c − A from B − A. This removes the displacement of A. On the revised four-season calendar, the difference recovers 34.7% of injected 0.4 Jupiter mass periods from 60 to 650 days. Using absolute A plus B − A recovers 58.0%.')
    y=s.para(y+9,'For the four cases with wider pericentre margins, a different test asks only whether excess motion is present. With the revised four-season dates, 90% power requires about 48 µas per axis on both relative positions, or about 111 µas each on absolute A and B − A.')
    s.note(y+9,'Methods 125–128. The examples were chosen using the observations. Their score differences have no discovery calibration. Finite integrations omit tides and relativity. The recovery fractions use 16 simulated visits with 30 µas errors per input and axis.')

def velocities(s):
    y=s.page('36   /   HD 206893 B','Four velocity measurements of B',
        'Two measurements per season can test the four examples on page 35. Subtracting the two velocity changes with the correct time scaling removes a separate zero point each year and a common linear drift.')
    y=s.section(y+13,'Proposed midpoints at Paranal')
    data=[['Visit','UTC date','UTC time','Min. altitude','Weight']]
    for i,q in enumerate(get('rv_short_dates',name='split')):
        data.append(['v'+str(i+1),q['utc'][:10],q['utc'][11:23],f"{f(q,'min_alt'):.1f}°",
                     f"{f(q,'coefficient'):+.6f}".replace('-','−')])
    y=s.table(y+2,[67,127,92,118,105],data,rh=20,left=(0,1),emph=(4,))
    y=s.caption(y,'Measure B in the barycentric velocity frame. Use D = (v2 − v1) − 0.866599 (v4 − v3). Recompute the ratio of elapsed times and the predictions if the dates move.')
    y=s.section(y+13,'Probability of flagging unexplained motion')
    data=[['Error, m/s','No satellite','Four cases','e = 0','e = 0.4','e = 0.8']]
    def prob(v):return '>99.9%' if v>.999 else pct(v)
    for sig in (50,100,150,200,300,500):
        m=one('rv_short_power',name='split',sigma=float(sig))
        data.append([str(sig),pct(f(m,'test'),2),prob(f(m,'least'))]+[
             prob(f(one('rv_short_orientation',name='split',sigma=float(sig),e=e),'isotropic'))for e in (0.,.4,.8)])
    y=s.table(y+3,[83,90,85,80,83,88],data,rh=20,highlight=(3,),emph=(2,))
    y=s.caption(y,'The second column gives the largest held-out false-alarm rate. The third takes the lowest power among the four selected orbits. The last three average over isotropic orientations and random phases for a 600-day, one-Jupiter-mass satellite.')
    y=s.call(y+13,'What a quiet result would leave open',
        'At 150 m/s per visit the target cases predict D near +982 or −1,275 m/s. The nominal acceptance interval runs from −857 to +594 m/s. At eccentricity 0.8, a randomly oriented and phased orbit triggers the same test only 22% of the time.')
    y=s.para(y+12,'The October 2028 measurement matters most in the six-date backup plan. Without it the least favorable case falls to 5% power at 150 m/s. An anomaly would require additional dates and independent checks of line profiles and instrument calibration.')
    y=s.para(y+9,'A residual bias of up to 100 m/s in D calls for widening each boundary by 100 m/s. Then 90% power for all four cases requires about 126 m/s per visit. At 150 m/s the weakest case drops to 75%.')
    s.note(y+9,'Methods 129–131. Forecasts use 16,384 posterior draws under the known system and a possible planet on A. Noise is independent and Gaussian. The limits apply to one prespecified contrast. Windows and precision are hypothetical.')

