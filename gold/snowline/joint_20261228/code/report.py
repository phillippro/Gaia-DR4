"""Typeset the seven-page research note. Figures and tabulated estimates are produced upstream."""
from shared import *
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from matplotlib import get_data_path

files=ROOT/'output'/'pdf'
dest=files/'Snowline_joint_population.pdf'
files.mkdir(parents=True,exist_ok=True)
W,H=A4;L=43.;D1=W-L;B=D1-L
INK='#172F46';MUTED='#425D71';TEAL='#006D69';BRICK='#AD4926';FINE='#CAD9DE';LIGHT='#E9F4F1';PALE='#F1F5F7'
fontpath=Path(get_data_path())/'fonts/ttf'
for name,f in [('S','DejaVuSans'),('B','DejaVuSans-Bold'),('T','DejaVuSerif'),('H','DejaVuSerif-Bold')]:
    pdfmetrics.registerFont(TTFont(name,str(fontpath/(f+'.ttf'))))
c=canvas.Canvas(str(dest),pagesize=A4,pageCompression=1,invariant=0)
c.setTitle('Does the giant-planet distribution follow the water snow line?')
c.setAuthor('Snow-line project')
c.setSubject('Gaia DR4, Hipparcos and radial velocity observations, 28 December 2026')
c.setCreator('Snow-line project | Reproducible research note')
def measure(s,font,pt):return pdfmetrics.stringWidth(s,font,pt)
def put(x,y,s,font='S',pt=10,col=INK,align='left'):
    assert not set(s)&set('\u2010\u2011\u2012\u2013\u2014\u2212'),s
    width=measure(s,font,pt)
    x-=(.5 if align=='center' else 1 if align=='right' else 0)*width
    assert x>=L-.05 and x+width<=D1+.05,(s,x,x+width)
    c.setFillColor(HexColor(col));c.setFont(font,pt)
    c.drawString(x,H-y-pt*.8,s)
def rect(x,y,w,h,fill):
    c.setFillColor(HexColor(fill));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def rule(y,col=FINE,lw=.55):
    c.setLineWidth(lw);c.setStrokeColor(HexColor(col));c.line(L,H-y,D1,H-y)
def wrap(s,font,size,width):
    lines=[]
    for line in s.split('\n'):
        z=''
        for word in line.split():
            more=(z+' '+word).strip()
            if measure(more,font,size)>width:
                assert z
                lines.append(z);z=word
            else:z=more
        lines.append(z)
    return lines
def paragraph(s,x=L,w=B,pt=10.05,lead=14.9,font='S',col=INK,after=9):
    global y
    for q in wrap(s,font,pt,w):
        put(x,y,q,font,pt,col);y+=lead
    y+=after
def headline(tag,title,lead,n):
    global y,num
    num=n
    c.bookmarkPage('page%d'%n)
    c.addOutlineEntry(title,'page%d'%n,0)
    rect(L,29,13,5,TEAL)
    put(L+21,27.2,'SNOW-LINE PROJECT     /     '+tag.upper(),'B',8.4,TEAL)
    put(D1,27.2,'RESEARCH NOTE     /     28 DEC 2026','B',8.1,MUTED,'right')
    rule(48)
    y=66
    size=min(23.7,B/measure(title,'H',1.))
    assert size>=18.
    put(L,y,title,'H',size);y+=size+14
    paragraph(lead,pt=11.4,lead=16.3,font='T',col=INK,after=11)
def heading(s):
    global y
    y+=5
    put(L,y,s,'B',11.25,TEAL);y+=20
def picture(name,desc):
    global y
    im=ImageReader(str(FIG/(name+'.png')))
    w,h=im.getSize();ht=h/w*B
    c.drawImage(im,L,H-y-ht,width=B,height=ht,mask='auto')
    y+=ht+5
    paragraph(desc,pt=8.7,lead=12.6,col=MUTED,after=12)
def table(head,rows,weights,hi=(),size=9.25,height=22,left=1):
    global y
    widths=B*np.array(weights)/sum(weights)
    for j,vals in enumerate([head]+list(rows)):
        if j==0:rect(L,y,B,height,PALE)
        if j in hi:rect(L,y,B,height,LIGHT)
        x=L
        for k,(v,w) in enumerate(zip(vals,widths)):
            font='B' if (j==0 or j in hi) else 'S'
            pt=size-.65 if j==0 else size
            color=MUTED if j==0 else TEAL if j in hi else INK
            assert measure(v,font,pt)<w-10,(num,j,k,v,w,measure(v,font,pt))
            put(x+6 if k<left else x+w-6,y+.5*(height-pt),v,font,pt,color,'left' if k<left else 'right')
            x+=w
        y+=height;rule(y)
    y+=10
def box(label,s):
    global y
    lines=wrap(s,'S',9.7,B-24)
    ht=33+len(lines)*14
    if y+ht<765:y=min(775-ht,y+19)
    rect(L,y,B,ht,LIGHT);rect(L,y,2.3,ht,TEAL)
    put(L+12,y+9,label,'B',9.7,TEAL)
    y+=25
    paragraph(s,x=L+12,w=B-24,pt=9.7,lead=14,after=8)
def end(links):
    global y
    print('page',num,'last content',round(y,1),'clearance',round(779-y,1),flush=True)
    assert y<779,('overflow',num,y)
    x=L
    for label,url in links:
        put(x,781.5,label,'S',8.0,TEAL)
        w=measure(label,'S',8.0)
        c.linkURL(url,(x,H-791,x+w,H-779),relative=0,thickness=0)
        x+=w+17
    rule(799)
    put(L,810,'GAIA DR4    /    HIPPARCOS    /    RADIAL VELOCITY','B',7.8,MUTED)
    put(D1,809.5,f'{num:02d}   /   07','B',8.55,TEAL,'right')
    c.showPage()
def ar(label,number):return (label,'https://arxiv.org/abs/'+number)
nap=ar('Naponiello et al. (2026)','2612.39610')
orb=ar('OpenOrbit (2026)','2612.30798')
cls=ar('Rosenthal et al. (2021)','2105.11583')
bon=ar('Bonomo et al. (2025)','2505.20035')
zhang=ar('Zhang et al. (2026)','2612.36627')
gil=ar('Gilbert et al. (2026)','2612.37650')
hg=ar('Brandt (2021)','2105.11662')
project=('Snow-line project','https://github.com/phillippro/Gaia-DR4/tree/main/gold/snowline')
def one():
    headline('Population result','Is there a giant-planet pile-up?',
        'Combining 443 Gaia candidates with 132 reconstructed radial velocity (RV) orbits gives no clear evidence for an extra concentration at the water snow line. A narrow, stationary doubling fits poorly. Disk evolution can hide a local excess.',1)
    picture('evidence','An amplitude of zero means no extra planets. A = 1 doubles the local density in each disk. Left, both surveys share A and have separate backgrounds. Right, simulated detection rates at a one-sided 5% threshold, including uncertainty in the observing windows.')
    amps=read(R/'amplitudes.csv')
    held=read(R/'held_out.csv')
    vals=[]
    for k,label in [('fixed','Static line'),('small_grains','Moving, small grains'),('grown_grains','Moving, grown grains'),('early','Early release')]:
        v=next(r for r in amps if r['sample']=='Gaia+RV' and r['band']=='planet' and r['feature']==k)
        z=sum(float(r['predicted_gain']) for r in held if r['feature']==k and r['band']=='planet')
        vals.append([label,f"{float(v['A']):.2f}",f"{float(v['delta']):+.2f}",f"{float(v['doubling']):+.2f}",f"{z:+.2f}"])
    table(['Planet model','Best A','Fit gain','A = 1 gain','Held-out gain'],vals,[36,13,15,16,20],hi=(1,2))
    paragraph('The background includes a smooth turnover and a possible feature at 1,400 days. Gains are in natural log units. The fit includes weak penalties. Prediction uses unseen groups of hosts and no penalty. Positive values favor the extra feature.')
    heading('A broad maximum is a different question')
    paragraph('A smooth peak near 2.45 au, as reported by Naponiello et al., can coexist with these results. The test asks whether the data require a further localized increase centered on a physical disk scale. It does not establish that the peak moves outward with stellar mass.')
    box('What the data can support','Treat the static doubling as disfavored under these assumptions. The disk histories, observational selection and small low-mass sample prevent a general exclusion of snow-line physics.')
    end([nap,orb,cls,project])
def two():
    headline('Survey accounting','What entered the comparison?',
        'The Gaia field and the RV sample use different selection rules. Each contributes its own likelihood. A target with both kinds of data stays on the RV side, where astrometry can inform its companion mass.',2)
    picture('selected_counts','Bars show measured or reconstructed orbital coordinates. Horizontal marks give the fitted no-excess prediction after selection. The shaded bin covers ±0.075 dex around the static line. Outer tails are omitted. The vertical scales differ.')
    table(['Survey role','Targets','Orbits','Hosts','Selection'],[
          ['Independent Gaia','338,599','443','443','5 to 20 Jupiter masses'],
          ['Main RV model','1,157','132','117','1 to 10 au'],
          ['Alternative CLS','493','59','51','Published recovery']], [28,15,13,12,32])
    heading('Why Gaia has a prominent central bin')
    paragraph('At the static line, Gaia has 202 selected orbits against 189.2 expected. RV has 18 against 26.3. The strong preference of Gaia for particular periods and masses can produce a large central count without a physical excess. The fit integrates over orbital uncertainty and a luminous binary alternative.')
    paragraph('The main RV list comes from a reconstruction of Figure 1 of Naponiello et al. and archive matches. Of 136 cold entries, four fall outside the fitted domain. The original planet ledger and star-specific recovery maps were unavailable for this analysis.')
    box('Check using published RV recoveries','Replacing the entire RV contribution with California Legacy Survey (CLS) data gives a static doubling score of -4.89. This check uses 338,514 Gaia targets after further overlap removal. It shares data with the main fit.')
    end([nap,bon,orb,cls])
def three():
    headline('Disk physics','A moving front spreads the signal',
        'A planet may preserve the ice-front radius at the time it stops tracking the disk. Two stars of the same mass can then host planets at quite different radii even if they form by the same process.',3)
    picture('disk_history','Both panels use a one-solar-mass host. Left, the median accretion track with irradiation and viscous heating. Right, the response after averaging a local doubling over release times and a 0.4 dex scatter in accretion rate.')
    heading('How to read a doubling')
    paragraph('The local density is multiplied by 1 + A G. In each disk G peaks at one and has a Gaussian width of 0.075 dex in log radius. A = 1 doubles the density at that disk’s ice front. The static reference places it at 2.7 au times stellar mass in solar units.')
    paragraph('For release times uniform in log age from 0.5 to 3 million years, the small-grain model places the median radius at 2.93 au. The central 68% spans 1.72 to 5.01 au. Averaging leaves only a 30% peak enhancement. Grain growth moves the median to 1.48 au.')
    heading('The early-release alternative')
    paragraph('Restricting release to 0.5 to 1 million years gives a fitted gain of 0.98 and a held-out gain of 1.07. The eight disk histories are correlated. In 8,192 shared simulations of a smooth population, 18% had a local score at least as strong somewhere among them. A separate calculation resampling hosts and observing windows gives 30%.')
    box('Physical interpretation','These are assumed disk histories. Present stellar age cannot identify the release time. A test with more leverage needs an independent constraint on that time, accretion scatter or later orbital migration.')
    end([ar('Baraffe et al. (2015)','1503.04107'),ar('Mulders et al. (2015)','1505.03516'),ar('Mori et al. (2021)','2105.13101'),gil])
def four():
    headline('Companion masses','What the orbital fits change',
        'A radial velocity orbit gives a minimum mass. The sky motion can constrain inclination, moving an object across a mass threshold. The eight examples below show why the underlying measurements matter.',4)
    picture('mass_checks','Orange ticks mark RV minimum-mass medians. Teal marks show the joint median and 16th to 84th percentiles from nonlinear fits. HD 221287 b and HD 39091 b use separate validation fits here. Their main population entries retain isotropic inclinations.')
    heading('Two practical mass checks')
    paragraph('Repeated two-orbit fits put HD 202206 c near 2.77 Jupiter masses. The figure reconstruction associated its period with a mass near 17.9. For HD 217786 b, the minimum mass is about 13.3 and the joint estimate is near 36.8, above the enhancement interval.')
    paragraph('Of the 136 reconstructed cold orbits, 99 pass the inclination checks. Only 61 gain more than five log likelihood units with the astrometric orbit. Four use the RV fit with isotropic inclinations and 33 need broader catalogue-based approximations. An accepted fit can still carry little inclination information.')
    heading('Comparison with Zhang et al.')
    paragraph('Of 70 systems in the comparison table, 38 are RV targets here. Matching by period within 5% gives 35 plotted orbits. The mass intervals overlap in 31 cases. Replacing the matched masses or dropping all 38 hosts leaves the static doubling disfavored on the RV side.')
    box('Scope of the orbit checks','The fits assume dark companions and local orbital solutions. HD 66428 and HD 30177 have inadequate support for a simultaneous outer orbit. We keep those two-orbit estimates out of the mass substitutions. Unseen companions and companion light can bias astrometric masses.')
    end([zhang,hg,orb,('NASA Exoplanet Archive','https://exoplanetarchive.ipac.caltech.edu/')])
def five():
    headline('Period recovery','How much does astrometry add?',
        'In 88 lower-mass systems, adding a planet to the measured data raises central period recovery from 72% to 81%. The comparison uses the same injected planet in both channels, including its phase and inclination.',5)
    picture('paired_recovery','Each panel uses 128 trial orbits per star per window, with true masses of 0.5 to 2 Jupiter masses. The three windows have equal width in log radius. The measured-data panel keeps the original signals and adds one planet at a time.')
    heading('The noise model matters')
    paragraph('In the full survey simulation the joint search flags 26.3% of correlated empty trials at a threshold trained on independent noise. With a fresh threshold trained on correlated controls the rate is 1.02%. The assumed correlations are a stress test. The measurements also contain genuine signals.')
    low=read(R/'low_recovery.csv')+read(R/'intact_lines.csv')
    rows=[]
    for k,label in [('lines','Independent noise'),('lines_corr','Correlated noise'),('lines_intact','Measured data')]:
        s=next(r for r in low if r['run']==k and r['window']=='central')
        rows.append([label,f"{float(s['rv_accurate']):.1%}",f"{float(s['joint_accurate']):.1%}",
                 f"+{float(s['gain'])*100:.1f}",f"{float(s['cluster_se'])*100:.1f}"])
    table(['Central window','RV only','Joint','Gain (pp)','Host SE (pp)'],rows,[35,15,13,17,20],hi=(3,))
    paragraph('Gains and standard errors use percentage points (pp) before rounding. The uncertainty groups all injections on a star. A match requires a period within 5% and a statistic above the corresponding threshold.')
    box('Reality check on known periods','After subtracting other fitted RV orbits, the circular period search recovers 93 of 136 catalogue entries with RV alone and 94 jointly. Three improved and two were lost. This is a reference-period check, with no new planet claim.')
    end([nap,hg,cls,orb])
def six():
    headline('Additional velocities','What a second RV survey adds',
        'For 57 stars, Hipparcos and Gaia identifiers link the primary survey to 8,975 further measurements from the California Legacy Survey (CLS). The longer record helps most at large distances.',6)
    heading('Period recovery in the same 57 systems')
    vals=read(R/'second_recovery.csv')
    rows=[]
    for name,band,zone in [('All, 1 to 10 au','all','all'),('All, 4 to 10 au','all','4-10'),
                             ('Jupiter mass, 1 to 10 au','jupiter','all'),('Jupiter mass, 4 to 10 au','jupiter','4-10')]:
        sel=[v for v in vals if v['noise']=='intact' and v['band']==band and v['region']==zone and v['metric']=='accurate']
        a=next(v for v in sel if v['before']=='primary_rv' and v['after']=='both_joint')
        b=next(v for v in sel if v['before']=='both_rv' and v['after']=='both_joint')
        rows.append([name,f"{int(a['trials']):,}",f"{float(a['initial']):.1%}",f"{float(b['initial']):.1%}",f"{float(a['final']):.1%}"])
    table(['Injected population','Trials','First RV','Both RVs','Both + sky'],rows,[35,13,16,17,19],hi=(2,))
    paragraph('The same orbits are added to the original measurements. A correct period is within 5%. All trials here pass a minimum-mass cut of 0.3 to 20 Jupiter masses. The Jupiter-mass subset also requires a true mass of 0.5 to 2. Rates include eccentricity weights. The rows overlap.',pt=9.25,lead=13.5,col=MUTED)
    paragraph('Among four listed planets with a second RV series, HD 114729 b now has a stable local fit. Its RV period is 1,132 ± 3 days and the joint mass is 0.93 Jupiter masses. HD 83443 c still has a poorly constrained outer orbit. Substituting the three passing fits changes the static doubling score by less than 0.01.')
    heading('Testing the search against published injections')
    replay=read(R/'cls_replay_summary.csv')
    rows=[]
    for name,k in [('Independent noise','independent_05'),('Correlated noise','correlated_05'),('Measured data','intact_05')]:
        r=next(x for x in replay if x['sample']=='all' and x['mass']=='all' and x['region']=='full' and x['proxy']==k)
        rows.append([name,f"{float(r['published']):.1%}",f"{float(r['estimated']):.1%}",f"{100*float(r['gap']):+.1f}",f"{100*float(r['cluster_se']):.1f}"])
    table(['Local search input','CLS','Local search','Gap (pp)','Host SE (pp)'],rows,[31,13,20,15,21])
    paragraph('These 65,382 matched trials use 546 CLS stars and the archived injection parameters. Both columns require a period within 5%. The local single-period search and the survey pipeline treat existing signals differently. A correct average recovery rate alone would not ensure correct selection at each radius.')
    box('Does the conclusion depend on the search?', 'In the 493-star replacement experiment, changing the recovery mask across eight versions gives scores from -4.97 to -4.74 for a static doubling and from -0.34 to -0.28 for a moving small-grain front. These are sensitivity checks on the same planets.')
    end([cls,bon,nap,hg])
def seven():
    headline('Follow-up','Where new data would help',
        'The three reference periods nearly coincide around one solar mass. Lower-mass stars separate them. Only four cold RV entries in the fitted sample orbit stars below 0.8 solar masses.',7)
    picture('period_predictions','Left, predicted periods for one Jupiter mass. The shaded range contains the 89-star pilot. Right, the RV entries in each host-mass interval after the population cuts. These counts include nonuniform survey coverage.')
    heading('1    Resolve the survey selection')
    paragraph('Obtain the original 1,167-star recovery maps, planet list, adopted mass definitions and follow-up triggers. Reconcile every discrepant entry and retain targets with no detections. Keep the same rules for models with and without an excess.')
    heading('2    Test the lower-mass sample without selecting on a peak')
    paragraph('Review HD 116443, HD 130992, HD 190404 and HD 202751 first as checks of measurement sensitivity. Keep all 89 pilot stars in the denominator and resolve the missing usable astrometry for HD 6101. At 0.74 solar masses, test 1,198, 1,400 and 1,627 days on equal terms. The apparent low-mass excess in the pooled fit weakens when that group gets its own background and loses predictive accuracy on held-out Gaia stars.')
    heading('3    Reserve an independent prediction')
    paragraph('Choose the disk histories and search range before examining new systems. Fit activity, trends and multiple companions. Repeat the complete selection with the new cadence. Require a gain over a flexible smooth model in independent stars and stable results when suspect systems are removed.')
    box('Decision for the next study','Use new observations to measure the stellar-mass dependence of the broad maximum and calibrate the detection process. A larger list of stars selected for acceleration alone cannot establish a snow-line origin.')
    end([project,nap,bon,cls])
if __name__=='__main__':
    for f in [one,two,three,four,five,six,seven]:f()
    c.save()
    print(dest)
