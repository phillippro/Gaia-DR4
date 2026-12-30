"""Survey and independent checks added after the initial 55 fields."""
import math
import extension as E
from evidence import one,load,f,get
L=43.;U=509.;R=L+U
ink='#112E42';ocean='#046C72';teal='#E3F4F0';mid='#476476';line='#D0E0E1';snow='#F1F7F7';amber='#A84726'
def pct(a,n=1):return f'{100*a:.{n}f}%'
def fmt(r,k,n=3):return f"{r[k]:.{n}f}"
def span(r,k,n=3,v=1.):
    a,b=[fmt({k:r[k+'_'+s]*v},k,n) for s in ['min','max']]
    return a if a==b else a+'–'+b
def guide(s,y,label,caption):
    y=s.section(y+16,label)
    return s.para(y,caption)
def wide_page(s):
    y=s.page('19   /   Survey III','34 additional wide pairs',
      'Both sources have absolute Gaia positions. Each 10–300 day search compares the same data with four hypotheses. All three evidence ratios are near one.')
    w=E.surveys()
    data=[['ID','Companion or field','Gaia A / B','RVs on A','A / 0','B / 0','AB / A']]
    for k,d in w.items():
        lab={'w02':'G 124−62 BC','w14':'HIP 54597 B','w27':'HD 164507 B','w32':'TYC 813-243-1 B','w33':'J1316+5735 B'}.get(k,d['short'])
        label=' †'if d['risk']else ' *'if k=='w30'else ''
        data.append([k.upper(),lab+label,str(d['a'])+' / '+str(d['b']),str(int(d['nrv']))]+[fmt(d,v)for v in ['A0','B0','AB_A']])
    y=s.table(y+14,[40,153,78,58,57,57,66],data,left=(0,1),size=8.65,rh=15.75,hs=8.15,highlight=(14,23,27,32,33))
    y=s.caption(y,'A / 0 and B / 0 add an orbit around the chosen body. AB / A adds B after allowing an extra planet on A. Teal rows have detailed tests on the following pages. The dagger flags numerical sensitivity. J2325 (*) is a blend control.')
    y=s.note(y+8,'These are survey fits. New velocities and special treatments of binary and blended sources are evaluated separately. See results/overview.csv for the full names, source identifiers, selections and cautions.')
def recovered(s):
    y=s.page('20   /   Sensitivity','Choosing a host is easier than discovery',
       'If a signal is imposed, precise stellar velocities can rule out a planet on the primary. A second question remains. Is there enough evidence for any new orbit at all?')
    w=E.surveys();d=E.survey_stats(w)
    y=s.section(y+17,'A comparison at the real Gaia visit times')
    y=s.para(y,'We injected signals at the measured dates in each of the 34 fields. The first two tests specify the true period, phase and orientation and give the alternatives equal odds. The blind search has to find the period and reject noise.')
    y+=23
    x=L+122;z=R-61
    def pos(t):return x+(z-x)*t
    for j in range(5):
        a=pos(j/4)
        s.rule(a,y,a,y+133)
        s.txt(a,y-6,str(25*j)+'%',8.3,'Body',mid,'center')
    for i,r in enumerate(d['rows']):
        h=y+i*35
        s.txt(L,h+16,r['mass'],9.8,'Strong',ink)
        for j,(key,col)in enumerate([('median_host',ocean),('median_moon',amber)]):
            t=h+4+j*11;v=r[key]
            s.rect(x,t,pos(v)-x,7.5,col)
            s.txt(R,t+7,pct(v),8.7,'Strong',col,'right')
    for i,(title,col)in enumerate([('Choose B over a matched planet on A',ocean),('Choose B over no extra body',amber)]):
        u=L+i*U/2
        s.rect(u,y+144,9,8,col);s.txt(u+15,y+151,title,9.1,'Body',ink)
    y=s.caption(y+159,'Bars show median probabilities across 102 system and period cells under Gaussian noise with shared scan errors. The mass of a matched object on A can exceed the planetary range.')
    y=s.section(y+18,'Finding the right period without being told where to look')
    rows=[['Injected mass','Median recovery','Best count','Best fraction']]
    for r in d['rows']:
        rows.append([r['mass'],pct(r['median_blind'],2),f"{r['max_count']:,} of 2,048",pct(r['max_count']/2048,2)])
    y=s.table(y+3,[150,128,118,113],rows,rh=20.2,highlight=(1,))
    y=s.caption(y,'A recovery requires a peak on B that beats A, clears the calibrated threshold and matches the period to 10%. Chance matches are included. The 20% case stretches the small-mass approximation.')
    y=s.call(y+14,'Why most mass limits are weak',
       'The typical 95th percentile of satellite mass is 99.0% of the corresponding prior percentile. Removing the most massive satellites can make sense for specific nearby systems. The wide sample gives little information on one-Jupiter-mass objects.')
    s.note(y+12,'Methods 60–61. The explorer gives all 1,836 cells, with three treatments of the astrometric errors and a separate test with an injected planet on A.')
def competing(s):
    y=s.page('21   /   Stellar alternatives','A stellar transit and an apparent orbit',
       'HIP 54597 and HD 164507 illustrate two risks. A strong preference between candidate hosts can survive even without a satellite. A good periodic fit can require an implausible mass.')
    h=E.hip()
    y=guide(s,y,'HIP 54597 • where is the missing light?',
      'The TESS dip repeats every 2.347718 days, with depth about 160 parts per million. The difference image peaks 2.5 arcseconds south of A. All 32 tested source comparisons prefer A to B. A close unresolved blend near A is still possible.')
    y=s.para(y+9,'We kept the long stellar orbit, then allowed a velocity signal at the transit time, a second short orbit on A and a satellite on B. The ratios below refer to additions to these models.')
    data=[['Comparison','Evidence ratio']]
    for k,name in [('T','Stellar velocity signal at the transit timing'),('B_match','B versus A at matched relative motion *'),
                   ('B','B versus the known system'),('AB_A','Add B with a planet allowed on A *'),('ABT_AT','Add B with both short stellar terms allowed')]:
        data.append([name,fmt(h[k],'factor',2 if k in ('T','B_match')else 5)])
    y=s.table(y+15,[362,147],data,highlight=(2,5))
    y=s.caption(y,'* At least one term has concentrated numerical weights. The matched comparison penalizes large stellar velocities. Adding B to the full stellar model changes the log evidence by just +0.00078.')
    y=guide(s,y,'HD 164507 • is the proposed motion physically possible?',
      'The 19.357-day maximum survives individual visit omissions. It predicts withheld time blocks poorly when the period is inferred only on the training data. The largest displacement also demands a mass outside the proposed range.')
    y+=14
    for j,(name,a,c,label)in enumerate([('13 Jupiter masses',.2,ocean,'0.20 mas'),('Coeval pairs tested',.72,ocean,'up to 0.72 mas'),('Unrestricted fit',2.,amber,'about 2 mas')]):
        z=y+23*j;s.txt(L,z+10,name,9.6,'Body',ink)
        s.rect(L+127,z,272,11,snow);s.rect(L+127,z,136*a,11,c)
        s.txt(R,z+10,label,9.45,'Strong',c,'right')
    y=s.caption(y+65,'The first row assumes a dark perturber and a visible component near 80 Jupiter masses. The second includes the dilution of motion by the second body’s light. A small signal can still be present in the noise.')
    y=s.call(y+16,'An unknown stellar planet has little effect here',
        'For HD 164507 the log increment from B is 0.0503 without another planet on A and 0.0505 with one. The stellar and satellite hypotheses make distinguishable predictions, but neither requires a substantial displacement of B.')
    s.note(y+10,'Methods 51–59 and 62–70. See the four-orbit contrasts, mass and light grids, scan tests and block predictions.')


def binaries(s):
    y=s.page('22   /   Multiple systems','Which member of a pair moved?',
      'A catalogue entry can combine the light of two objects. The separation, direction and flux ratio then matter for the astrometric centre. We used resolved images to test the host labels.')
    y=guide(s,y,'A direct check on USco 1610−1913',
      'The inner stellar companion Ab provides a second reference. A shift of Aa moves both the measured Ab−Aa and B−Aa separations in the same direction. A shift of B changes only B−Aa. The two differences share pointing and centroid errors.')
    y=s.para(y+9,'Modeling Ab reduces the extra scatter on Aa from 0.216 to 0.092 mas. The factor for a 1–13 Jupiter mass satellite is 0.992, or 0.991 allowing a planet on Aa.')
    y=guide(s,y,'Separate positions inside the companion',
      'Fit a pair of light sources to Gaia images, screen the window origins and use the internal separation as well as the absolute location. The last column compares matched displacements between members 1 and 2. The first two factors allow a new object around each member in turn.')
    rows=[['Pair','Visits','1 / 0','2 / 0','1 / matched 2'],['G 124−62 BC','43','0.955','1.005','0.953'],
          ['J1347−7610','80','0.981','1.047','0.969'],['J1316+5735 B','89','0.986','0.971','1.008']]
    y=s.table(y+13,[159,71,82,80,117],rows,rh=22)
    y=s.caption(y,'Conditional image tests with 1–13 Jupiter masses. Require the outer pericentre to exceed five times the inner apocentre. The inferred mass for J1347 is sensitive to the upper mass limit.')
    y=guide(s,y,'J1316 has structure in both A and B',
      'The image analysis retains 92 visits on A and 89 on B. A 1.030-day brightness modulation is concentrated on A. Including the variable light shifts the inferred stellar photocentre. With four choices of perturbed components, adding a satellite after a stellar planet gives factors of 0.949–0.966.')
    y=s.call(y+16,'A second identifier can repeat the same photons',
      'In J2325, 255 of 312 visits under the second stellar identifier share a transit ID with the first. The apparent 161-day signal changes with the scan-direction model. We treat the primary as a blend, with no reliable new planet or satellite.')
    s.note(y+12,'Methods 46–50 and 71–92. The reference survey keeps the original visit counts. The image analysis rejects duplicate or unsuitable windows and uses a different likelihood.')
def star(s):
    y=s.page('23   /   Independent data','J1351 A and its two short periods',
      'Three older APOGEE measurements test predictions from the two absolute Gaia tracks and 70 stellar velocity visits. They strongly reduce the probability assigned to a 1.26-day period.')
    y=guide(s,y,'An independent spectrograph and two velocity differences',
      'The three velocities span 346 days and differ by only 27 m/s before calibration. We used 77–84 field stars per pair of dates to estimate offsets and an 85 m/s noise floor. The two instruments have independent velocity zeros but must see the same orbital direction.')
    data=E.tracks()
    rows=[['Gaia velocity reduction','A / 0 before','A / 0 after','B / 0 after','AB / A after']]
    for r in data:rows.append([r['name']]+[fmt(r,k)for k in ['Abefore','A','B','AB']])
    y=s.table(y+13,[162,94,82,81,90],rows,rh=21.4,highlight=(1,2))
    y=s.caption(y,'Before and after adding APOGEE. These are alternative reductions of the same Gaia photons. The period prior spans 0.5–300 days. Masses in this comparison are 1–13 Jupiter masses.')
    y=s.section(y+16,'Period probability within the model with a planet on A')
    y+=9
    q=[a for a in E.aliases()if a['vis']=='all']
    def x(a):return L+147+(math.log10(a)+4.2)*100
    for t in [-4,-3,-2,-1]:
        s.rule(x(10.**t),y,x(10.**t),y+113)
        s.txt(x(10.**t),y+126,str(10.**(t+2)).replace('.0','')+'%'if t>=-2 else ('0.01%' if t==-4 else '0.1%'),8.4,'Body',mid,'center')
    for i,r in enumerate(q):
        l='Published' if r['kind']=='pub'else 'Gl 752'
        h=y+12+i*29.5
        s.txt(L,h+3,l+'   /   '+r['period']+' d',9.6,'Body',ink)
        a,b=[r[k]for k in ('initial_fraction','final_fraction')]
        s.rule(x(a),h,x(b),h,mid,1.05)
        s.dot(x(a),h,4.1,amber);s.dot(x(b),h,4.1,ocean)
    y+=148
    for j,(txt,col)in enumerate([('Before APOGEE',amber),('With APOGEE',ocean)]):
        u=L+130*j;s.dot(u+4,y-3,3.6,col);s.txt(u+14,y,txt,9.,'Strong',ink)
    y=s.caption(y+5,'Logarithmic scale. The intervals extend by 1/1,900 cycles per day on either side of each selected frequency. The 1.261-day share falls from 6.28% to 0.25% with published velocities, and from 0.94% to 0.035% with Gl 752.')
    y=s.call(y+17,'A matched ratio of 14.71 still leaves the satellite unsupported',
      'Using the Gl 752 spectrum and the same relative sky motion, the B factor is 0.994 against the known system. The A factor is only 0.0675. The ratio between them penalizes the stellar copy without providing evidence that an orbit exists.')
    s.note(y+11,'Methods 105–106. The narrow timing test was selected with Gaia. Its conditional evidence depends on the treatment of the velocity noise. The full-period comparison accounts for the search across periods.')
def both(s):
    y=s.page('24   /   Two velocity series','Independent spectra at A and B',
       'We found repeated observations of five more primaries and five companions in SDSS DR17. One system has both. Stellar velocities can remove alternatives without detecting motion on B.')
    y=s.section(y+17,'Adding infrared visits of A')
    rows=[['Primary','Visits','A / 0 before','A / 0 after','B / 0 after','AB / A after']]
    for a in E.ir():
        rows.append([a['name'],a['IR']]+[fmt(a,k)for k in ['before','BF_A0','BF_B0','BF_AB_A']])
    y=s.table(y+3,[126,49,89,76,80,89],rows,rh=20.8,highlight=(5,))
    y=s.caption(y,'These fits include pericentre and mass cuts. Two FU Tau visits are flagged. LP 465−70 has a weak visit. For J0207, one noise model gives A / 0 of 10.69, but 10 of 36 controls are at least as discrepant.')
    y=guide(s,y,'How much do the optical spectra of B change the odds?',
        'We reconstructed all 49 exposure times contributing to 11 coadded spectra. A change of classification between SDSS and BOSS introduces a median shift of −15.13 km/s in 482 controls. Correcting it reduces the apparent change on J1316 B to +1.25 ± 10.66 km/s.')
    rows=[['System','Spectra','Exposures','AB / A multiplier','1 Jupiter mass bound']]
    for a in E.optical():
        rows.append([a['name'],int(a['coadds']),int(a['red']),fmt(a,'update_AB',5),fmt(a,'unit_low')+'–'+fmt(a,'unit_high')])
    y=s.table(y+14,[124,67,72,111,135],rows,rh=20.8,highlight=(4,))
    y=s.caption(y,'The last column bounds the multiplier for one moving spectrum at periods of at least ten days and eccentricity up to 0.8, with an unknown zero point and equal node signs. LP 216−41 has an uncertain identification. LP 312−49 and J1316 have possible additional motion within B.')
    y=s.call(y+15,'TYC 813-243-1 combines all four types of information',
      'There are 59 and 62 absolute positions, 13 Gaia velocities and three infrared visits on A plus three optical spectra on B. Using the full survey prior, AB / A is 0.98665 after the infrared visits and 0.98190 after adding B. A close image complicates this case.')
    s.note(y+10,'Methods 107–109. The lower table measures changes to the original survey fits. The independent velocity reductions and alternative error models use the same observations.')


def transit(s):
    y=s.page('25   /   Transit search','Two possible timings in J1316',
       'We measured A, B and nearby stars in the same TESS images. Including high-background exposures and reassigning the light of a nearby source changes the leading period.')
    y=s.section(y+17,'Blind searches on the light assigned to B')
    rows=[['Field','Points','Days','Events','0.45 d blocks','2 d blocks']]
    for d in load('tess_transits'):
        rows.append([E.SITES[d['key']],f"{int(d['nh']):,}",fmt0(f(d,'P'),5),d['ntrans'],pct(f(d,'p_short')),pct(f(d,'p_long'))])
    a,b=E.times()
    rows.append(['J1316 restored','14,417',fmt(a,'period',5),14]+[pct(x)for x in a['tail']])
    y=s.table(y+4,[119,71,77,64,94,84],rows,highlight=(3,4))
    y=s.caption(y,'Each tail compares to the largest peak after random signs are applied to time blocks. The two J1316 searches overlap. The last row uses 1,024 trials per block length. The first three each use 256.')
    y=guide(s,y,'The extra windows at 14.33 days',
       'An event in sector 22 also overlaps the archive alert at 68.98 days. It cannot count as independent confirmation. The five newly available windows show a loss on B of 0.724 ± 0.413 electrons/s. Allowing the profile and source to vary gives a control tail of 0.293.')
    y=s.section(y+17,'At 9.19 days the neighbour brightens')
    y+=11
    X=lambda x:L+199+113*x
    for q in [-1,-.5,0,.5,1]:
        s.rule(X(q),y,X(q),y+96,mid if q==0 else line,1 if q==0 else .55)
        s.txt(X(q),y+109,f"{q:g}".replace('-','−'),8.7,'Body',mid,'center')
    for j,(name,q,d)in enumerate(a['loss']):
        h=y+17+31*j;c=amber if j==1 else ocean
        s.txt(L,h+3,('B alone','Neighbour','Sum')[j],9.55,'Strong',ink)
        s.rule(X(q-d),h,X(q+d),h,c,2.3);s.dot(X(q),h,4.25,c)
        s.txt(R,h+3,f'{q:.3f} ± {d:.3f}'.replace('-','−'),9.5,'Strong',c,'right')
    y=s.caption(y+117,'Apparent flux loss in electrons/s with local errors. For the sum, use identical time weights on both channels and include their negative covariance. The individual estimates use their own weights.')
    y=s.call(y+17,'The total deficit is only 1.93 standard errors',
       'An equal and opposite change in the assigned light accounts for 91.5% of the two-channel statistic. This makes the division of light between the sources a serious concern. The data cannot establish an eclipse on B.')
    s.note(y+10,'Methods 93–99. Both timings were selected using TESS. The follow-up on the next page tests the predictions against independent ground-based images and absolute astrometry.')
def fmt0(a,n):return f'{a:.{n}f}'
def joint(s):
    y=s.page('26   /   Timing and astrometry','Do the other data confirm either dip?',
       'Use the same conjunction time and period to predict the loss of light in archival ZTF images and the orbital motion in the Gaia images. Allow a separate planet around the star.')
    d=E.times()
    y=guide(s,y,'Measure flux even when the catalogue misses the source',
       'We remeasured 1,273 optical images in three filters. The reference test uses 902 clean r and 155 clean i observations of B. It averages over 8,192 timing samples around each TESS peak and a common positive optical depth.')
    rows=[['Timing','Signed depth','Optical factor','Phase tail','Field tail']]
    for r in d:
        a=r['free']
        rows.append([fmt(r,'period',5)+' d',f"{a['measured']*100:.2f} ± {a['error']*100:.2f}%",fmt(a,'factor'),fmt(a,'rank_exact'),fmt(a,'field_p')])
    y=s.table(y+12,[100,135,102,88,84],rows,rh=22)
    y=s.caption(y,'The phase tail uses 2,047 shifts of the reference timing. The field tail allows any of eight locations to do as well as B. The optical factors are relative to zero depth, conditional on the TESS timing.')
    y=guide(s,y,'Predicted astrometric and velocity signatures',
      'Assume a circular transiting orbit on one member of B. The ranges span four assignments of the possible perturbers to the members of A and B. The velocities refer to the individual component, which can be diluted in a blended spectrum.')
    rows=[['Days','Mass','Sky size, µas','Velocity, m/s','Gaia factor','Combined']]
    for r in d:
        for m in ['1.0','5.0','13.0']:
            v=r['sky']['free_0.0_'+m]
            rows.append([fmt(r,'period',3),m,span(v,'amp50',1,1000.),span(v,'K50',0),span(v,'sky_bothA',5 if m=='1.0'else 4),span(v,'joint_bothA',4)])
    y=s.table(y+12,[56,43,89,91,116,114],rows,rh=20.7,size=9.,highlight=(1,4))
    y=s.caption(y,'Masses in Jupiter units. Size and velocity columns give medians. The Gaia factor is the incremental evidence from the positions at the optical timing weights. The combined factor includes the optical data.')
    y=s.call(y+15,'Little gain from Gaia at these periods',
      'Neither timing has convincing external support. These factors leave out the TESS search penalty and the geometrical probability of a transit. An independent velocity measurement of the correct component could provide a stronger test.')
    s.note(y+10,'Methods 94 and 100–101. In 128 simulated transiting systems at the reference brightness, the TESS search recovered 17 for a radius ratio of 0.20 and 69 for 0.30. Random inclinations reduce those estimates to 1.2% and 3.6%.')
def surface(s):
    y=s.page('27   /   Rotating surfaces','One atmosphere, two wavelength tests',
      'Could changes in the light of a rotating CD−35 2722 B explain the line shifts? Require one velocity and one surface pattern to reproduce two disjoint parts of the spectrum.')
    y=guide(s,y,'What happens when part of the spectrum is withheld?',
       'Using four pairs of velocity strips on the disk, we can reproduce the observed rigid shift, asymmetry and temperature-sensitive change with or without the proposed orbital shift. But the two maps predict a positive gradient with wavelength. The observed gradient is negative.')
    y=s.section(y+17,'Fitting both wavelength groups at once')
    y=s.para(y,'Let the contrasts change smoothly with wavelength. Bound the fractional change of each local mixture weight and minimize the larger residual distance in the two groups. The table gives the result after applying the map to the pixels and repeating the extraction.')
    q=E.contrast();w=[a for a in q if a['cap']=='0.7']
    rows=[['Local line spectrum','Cap','No shift','Published shift','Inside boundary']]
    for a in q:
        if a['code']!='emp'and a['cap']=='0.5':continue
        p,b=a['published']['pass'],a['zero']['pass']
        decision='Both'if p and b else 'Shift only'if p else 'Zero only'if b else 'Neither'
        rows.append([a['name'],pct(float(a['cap']),0),fmt(a['zero'],'loss',2),fmt(a['published'],'loss',2),decision])
    y=s.table(y+13,[149,57,79,108,116],rows,rh=20.,highlight=(1,2))
    y=s.caption(y,'Both bands have to be within the reference cutoff of 33.80 for the given velocity. The published shift has a semiamplitude of 318.48 m/s at 171.112 days. The cap constrains local mixture weights.')
    assert sum(a['zero']['pass'] and a['published']['pass'] for a in w)==4
    y=s.call(y+16,'The surface assumptions change the answer',
       'At the 50% cap only the published shift fits this empirical model. At 70% both shifts fit. We gave the surface the proposed time dependence. An atmospheric explanation would still need a reason to follow that waveform over many rapid rotations.')
    s.note(y+12,'Methods 102–104. These are retrospective compatibility tests. The cutoff assumes Gaussian independent nights. A model inside the boundary does not measure the chance that this specific pattern occurs in nature.')

