"""Internal observing notes. The anonymous attachments are compiled separately."""
from common import *
import os,importlib.util
from xml.sax.saxutils import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
W,H=A4
F=Path(importlib.util.find_spec('matplotlib').origin).parent/'mpl-data/fonts/ttf'
for family,font in [('Body','DejaVuSans.ttf'),('Heavy','DejaVuSans-Bold.ttf'),('Serif','DejaVuSerif.ttf')]:
    pdfmetrics.registerFont(TTFont(family,str(F/font)))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Heavy')
NAVY='#102D40';BODY='#233F4A';GRAY='#4B626B';TEAL='#036D6C';OCHRE='#994620'
PAPER='#F3F7F8';LINE='#D8E4E5';SEA='#E6F3F0';WHITE='#FFFFFF';SAND='#FFF2E6'
M=39.;L=W-2*M
def text(x,y,s,pt=9.,font='Body',color=BODY,limit=0,align='left'):
    s=str(s)
    wid=pdfmetrics.stringWidth(s,font,pt)
    assert not limit or wid<=limit+1.1,(s,round(wid),limit)
    if align=='right':x-=wid
    c.setFillColor(HexColor(color));c.setFont(font,pt)
    c.drawString(x,H-y,s)
def rect(x,y,w,h,col):
    c.setFillColor(HexColor(col));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def rule(x,y,w,col=LINE,h=.6):rect(x,y,w,h,col)
def para(y,s,x=M,w=L,pt=9.2,lead=13.6,col=BODY):
    a=Paragraph(s,ParagraphStyle('own',fontName='Body',fontSize=pt,leading=lead,textColor=HexColor(col),splitLongWords=False))
    _,h=a.wrap(w,1200)
    a.drawOn(c,x,H-y-h)
    return y+h
def sec(y,s):
    text(M,y+11,s,11.6,'Heavy',NAVY,L)
    return y+21
def note(y,title,desc,warm=False):
    h=Paragraph(desc,ParagraphStyle('a',fontName='Body',fontSize=9.2,leading=13.6,splitLongWords=False)).wrap(L-27,1500)[1]+38
    rect(M,y,L,h,SAND if warm else SEA);rect(M,y,2.8,h,OCHRE if warm else TEAL)
    text(M+13,y+16,title,9.9,'Heavy',OCHRE if warm else TEAL,L-27)
    para(y+23,desc,M+13,L-27)
    return y+h
def begin(n,rubric,title,subtitle):
    c.bookmarkPage('p'+str(n));c.addOutlineEntry(title,'p'+str(n))
    text(M,37,'EXOSATELLITES     /     OBSERVING PLAN',8.3,'Heavy',TEAL)
    text(W-M,37,rubric.upper(),8,'Heavy',GRAY,212,'right')
    rule(M,48,L,TEAL,1.2)
    text(M,84,title,23,'Serif',NAVY,L)
    y=para(97,subtitle,pt=9.8,lead=14.2,col=GRAY)
    rule(M,793,L)
    text(M,810,'INTERNAL   /   30 DEC 2026      •      Keep separate from the ESO science attachment',7.8,'Body',GRAY)
    text(W-M,810,f'{n:02d}   /   06',8,'Heavy',TEAL,86,'right')
    return y+18
def end(y):
    print('Page',c.getPageNumber(),'ends at',round(y,1),flush=True)
    if y>784:raise ValueError(y)
    c.showPage()
def tab(y,labels,rows,widths,right=(),rh=21,pt=8.55,head=8.2):
    widths=[L*w/sum(widths) for w in widths]
    for i,row in enumerate([labels]+list(rows)):
        assert len(row)==len(widths)
        rect(M,y,L,rh,NAVY if i==0 else (PAPER if i%2 else WHITE))
        x=M
        for j,(val,wid)in enumerate(zip(row,widths)):
            ra=j in right
            text(x+(wid-6.5 if ra else 6.5),y+rh/2+2.9,val,pt if i else head,'Heavy' if not i else 'Body',
                 WHITE if not i else (TEAL if j==0 else BODY),wid-13.,'right' if ra else 'left')
            x+=wid
        y+=rh
    rule(M,y,L)
    return y
def link(y,label,url,desc):
    text(M,y,label,8.95,'Heavy',TEAL,177)
    text(M+190,y,desc,8.55,'Body',BODY,L-190)
    c.linkURL(url,(M,H-y-3,M+183,H-y+10),relative=0,thickness=0)
    return y+16.3
def dt(x,fmt='%d %b'):
    return date.fromisoformat(x[:10]).strftime(fmt)
def signed(v,n=1):
    return ('{:+.'+str(n)+'f}').format(float(v)).replace('-','−')
def start():
    y=begin(1,'Programme choice','Two tests for satellite candidates',
            'Prepare the spectroscopy first. The short astrometric programme can return an orbital measurement on its own. Decide on the longer request after checking the precision on both targets.')
    y=tab(y,['Science attachment','Instrument','Visits','Time','Illustrative dates'],[
        ['CD−35 2722 B','VLT / CRIRES+','8','8 h','Jan–Apr 2028'],
        ['HD 206893 pilot','VLTI / GRAVITY','4','4 h','May–Aug 2027'],
        ['HD 206893 monitoring','VLTI / GRAVITY','12','12 h','May–Nov 2028 and 2029']],
        [139,114,46,46,172],right=(2,3),rh=24)
    y=para(y+8,'Three independent drafts. The 24 h total applies only if all three are pursued. Each proposal has a separate scientific objective and budget. Neither telescope time nor the observing windows are secured.',pt=8.7,lead=12.6,col=GRAY)
    y=sec(y+19,'First priority    /    Test the spectrum of B')
    y=para(y,'The H-band variation of CD−35 2722 B depends on how the reduction treats changing line wings. A satellite should shift lines in another wavelength band at the predicted phase. Compare the same nights in H and K, using the K velocities alone for the first test. A planet around the star cannot directly impose this motion on the spectrum of B.')
    y=note(y+13,'What a positive result would mean','At 100 m/s per visit the eight-night test has 83% power for a 222 m/s signal when the observations must determine the scatter. At 120 m/s amplitude this falls to 31%. Coherence across bands supports an orbit. Confirmation still requires repeatable phase and tests of line distortions.')
    y=sec(y+19,'Earliest opportunity    /    Measure the motion of c')
    y=para(y,'HD 206893 B was measured relative to a moving star. A second imaged body, c, can remove the direct motion of the star from the positional difference. The predicted B−c displacement is 11.5 mas over 104 days. Four visits are enough to measure the arc and test repeatability. They cannot establish the proposed 0.76-year period.')
    y=sec(y+18,'Decision on the 12-hour extension')
    y=para(y,'Use the pilot or a separate reduction of comparably short integrations to measure the full error covariance. If the precision on B is near 60 µas per coordinate and stable, the proposed two seasons can test a large wobble. A reliable advantage over a stellar planet also needs the primary’s absolute astrometry, velocities and an informative c likelihood.')
    y=note(y+14,'When to revise the request','At the exposure-scaled 100 µas error for B, twelve visits alone have only 15% power for the nominal edge-on satellite. At this precision, revise the exposure strategy or centre the proposal on orbital motion and larger satellites. A missing signal would be inconclusive.',True)
    y=para(y+12,'The science attachments are anonymous drafts. The investigators must confirm the call, matching protected targets, final pointing, time accounting, roles and previous awards before filing.',pt=8.6,lead=12.6,col=GRAY)
    end(y)
def cdpage():
    y=begin(2,'CRIRES+   /   windows','CD−35 2722 B in two bands',
        'Collect two AB nod pairs per setting. Alternate H1567 and K2166 within a single block. The velocities below are conditional predictions from the archived one-orbit solution, relative to its constant offset.')
    rr=[r for r in read(O/'cd_visits.csv') if r['plan']=='late']
    data=[]
    for r in rr:
        data.append([r['visit'],dt(r['window_start'])+' – '+dt(r['window_end']),dt(r['mid_utc'])+'   '+r['mid_utc'][11:],
                     r['order'],r['max_airmass'],signed(r['BERV_kms'],2),signed(r['nominal_ms'],0)])
    y=tab(y,['ID','2028 window','Midpoint UTC','Order','Max X','BERV','RV'],data,[32,118,106,56,64,75,65],right=(4,5,6),rh=20.6)
    y=para(y+7,'BERV is the barycentric velocity correction in km/s. RV is in m/s. Max X is the largest airmass in the hour. For visit 8 the representative start is on 11 April at 23:50 UTC. Use actual exposure times for analysis.',pt=8.5,lead=12,col=GRAY)
    y=note(y+13,'Match the atmospheric spectrum, change the orbital velocity','Visits 5 and 8 sample almost the same barycentric correction, within 0.10 km/s. Their nominal Doppler shift differs by 275 m/s. Between visits 3 and 8 the predicted velocity changes by 627 m/s. If dates move, recalculate the comparison before interpreting a discrepancy.')
    y=sec(y+16,'Power to recover a signed amplitude in K alone')
    scat=read(O/'cd_scatter.csv')
    data=[]
    for sig in [100,150]:
        for amp in [120,222,318.48]:
            v=only(scat,plan='late',model='constant',sigma=sig,K=amp)
            data.append([str(sig)+' m/s',str(round(amp))+' m/s',v['se']+' m/s',fmt(100*float(v['p_known']),1)+'%',fmt(100*float(v['p_estimated']),1)+'%'])
    y=tab(y,['Visit error','Amplitude','Error on fit','Known noise','Fitted noise'],data,[95,97,109,110,106],right=(1,2,3,4),rh=19.4)
    y=para(y+9,'The fixed-waveform test fits one offset and one signed amplitude. The 1% one-sided threshold uses a normal distribution with a calibrated variance, or Student’s t with six degrees of freedom for a common unknown variance. These are planning estimates for independent Gaussian errors.',pt=8.9,lead=12.9)
    y=sec(y+15,'If the period is slightly different')
    y=para(y,'For a true period 2 days longer, the 222 m/s case at known 100 m/s errors falls to 70% recovery. A 17-period secondary search from 167.11 to 175.11 days gives 86% after calibrating the largest statistic. Keep the primary result separate. A new period or a shifted phase needs an independent replication.',pt=9.,lead=13)
    end(y)
def hdpage():
    y=begin(3,'GRAVITY   /   windows','HD 206893 with a common reference',
        'Keep A on the fringe tracker. Predicted positions are offsets from A in milliarcseconds, with east and north positive. The table lists true object positions. The fibre may require an outward adjustment for c.')
    rr=read(O/'hd_visits.csv')
    for i,(label,data)in enumerate([('Pilot     /     2027',rr[:4]),('Monitoring     /     2028',rr[4:10]),('Monitoring     /     2029',rr[10:])]):
        y=sec(y if i==0 else y+14,label)
        a=[]
        for r in data:
            a.append([dt(r['mid_utc']),r['mid_utc'][11:],dt(r['window_start'])+' – '+dt(r['window_end']),r['n_screened'],
                   *[signed(r[k]) for k in ['B_east','B_north','c_east','c_north']]])
        y=tab(y,['Date','UTC','Envelope','N','B east','B north','c east','c north'],a,[61,51,119,32,65,63,64,62],right=(3,4,5,6,7),rh=19.5,pt=8.4)
    y=para(y+9,'N counts nights passing the geometric screen inside each envelope. Dates and times are illustrative midpoints. Some envelopes contain gaps. The machine-readable visit list gives individual dates. ESO absolute time intervals refer to the start of an observing block.',pt=8.6,lead=12.1,col=GRAY)
    y=note(y+13,'Refresh offsets before building the observing blocks','Place the science fibre on B. Follow the predicted position of c down to 80 mas. At smaller separations in this plan, place the fibre 80 mas from A at the same position angle. Three late visits need this change. Use the fibre columns when checking the final offset calculation.')
    end(y)
def exposure():
    y=begin(4,'Observing blocks','What fits in an hour',
        'These estimates use the public Period 118 manuals. Validate the observing blocks in p2 with the instrument package for the actual period. Allow for every calibration before rounding the request.')
    y=sec(y,'CRIRES+    /    58 min 27 s per visit')
    y=tab(y,['Component','Calculation','Time in seconds'],[
        ['Preset and AO acquisition','360 + 240','600'],
        ['Two settings and one change','130 + 150 + 80','360'],
        ['Nodding and readout','2 × (2 × 19 + 26) + 8 × 2.4','147.2'],
        ['Science on B','2 bands × 4 × 300','2,400'],
        ['Total per visit','Eight visits cost 7.79 h','3,507.2']],
        [193,203,121],right=(2,),rh=20.8)
    y=para(y+10,'Acquire the brown dwarf in the 0.2 arcsec slit. Lock AO on A at R = 10.68. Use B for slit viewing. Position the slit near 147° east of north to exclude A. A 6 arcsec nod throw and the jitter range must fit in the slit. Recheck A in the acquisition image and enter the propagated guide coordinates in the separate NGS fields.')
    y=para(y+9,'The ESO exposure calculator gives a median S/N of 16.0 per pixel around 1.610 µm and 18.1 near 2.345 µm in a 300 s integration. Assumptions include a point source, an 1800 K blackbody scaled to each band, nine extraction pixels, 50% turbulence category, airmass 1.5, PWV 5 mm and a full Moon 30° away. Avoid inferring RV precision by scaling pixel S/N alone.',pt=8.85,lead=12.8,col=GRAY)
    y=sec(y+18,'GRAVITY    /    59 min 20 s per visit')
    y=tab(y,['Component','Calculation','Time in seconds'],[
        ['Dual-field acquisition','Four UTs, on-axis','800'],
        ['Regular exposure overhead','14 × 40','560'],
        ['Three A brackets','3 × (object + sky) × 16 × 1','96'],
        ['B and sky','4 × 8 × 30','960'],
        ['Dark Hole at c','DIT 1 s, NDIT 84, all included','184'],
        ['c and sky','4 × 24 × 10','960'],
        ['Total per visit','720 s on each companion','3,560']],
        [193,203,121],right=(2,),rh=20)
    y=para(y+10,'Use the A–B–A–c–A sequence with A as the fixed fringe tracker. Observe in K at medium resolution, combined polarisation, GPAO natural-guide visible mode and metrology ON. Measure the Dark Hole just before c. Each companion sequence has three object exposures followed by sky. The c object exposures plus ordinary overheads take 14 minutes.')
    y=note(y+14,'Check the tight GRAVITY timing margin','Only 40 s remain under the one-hour limit. Confirm the moving fibre, Dark Hole and host brackets as one sequence. If necessary redesign the visit and repeat the precision calculation. The current budget assumes stand-alone astrometry and no external visibility calibrator.',True)
    end(y)
def limits():
    y=begin(5,'Evidence and limitations','What would count as confirmation?',
        'A periodic displacement, a mass estimate and a secure host assignment are different results. Record the decision rules before inspecting the new velocities or positions.')
    y=sec(y,'CD−35 2722 B    /    A spectral test')
    y=para(y,'Fit the exact archived one-orbit waveform to K alone with a free signed amplitude and zero point. Keep the extraction blind to the candidate phase. Inject real translations and changing line wings before extraction. Evaluate noise with sky, telluric, nod, detector and order splits. Report the primary statistic even if a different period or a different mask gives a stronger signal.')
    y=para(y+9,'Compare H and K with their covariance. At independent 100 m/s errors per visit the uncertainty on the amplitude difference is 73 m/s. A small measured difference does not rule out line-profile changes. Claim an orbit only after checking repeatability across phases, atmospheric models and molecular species.')
    y=sec(y+18,'HD 206893    /    Which object moved?')
    y=para(y,'A dark 0.4 Jupiter-mass satellite would give B a 127 µas reflex at 0.76 years. The same angular amplitude requires about 7.7 Jupiter masses orbiting A. A displacement of A contributes to both relative vectors. Measure B−c by differencing those vectors at a common epoch. Model the motion of c and its dynamical response. Include A’s absolute astrometry and radial velocities once.')
    y=sec(y+17,'Recovery of a circular, edge-on 0.4 Jupiter-mass satellite')
    data=[]
    for name,descr in [('paired','Two seasons'),('combined','Pilot + two seasons')]:
        for b,d in [(60,100),(100,225)]:
            def pval(series,c0,m='quad'):
                v=only(read(O/'hd_power.csv'),sampling=name,trend=m,orbit='edge',series=series,sigma_B=b,sigma_c=c0)
                return fmt(float(v['p04'])*100,1)+'%'
            data.append([descr,f'{b} / {d}',pval('BA',0),pval('Bc',d),pval('BA',0,'cubic')])
    y=tab(y,['Data','B / c error','B−A','B−c','B−A, cubic'],data,[164,97,72,76,108],right=(1,2,3,4),rh=22)
    y=para(y+9,'Errors are per coordinate in µas. The first two tests remove a quadratic in each axis after subtracting the nominal wide orbits. The last allows a cubic instead. A fixed 277.59 d period, random orbital phase and a 1% local threshold are used. The c term adds noise and the two tests share the same B measurements.',pt=8.8,lead=12.8,col=GRAY)
    y=note(y+14,'A useful result even when the host remains ambiguous','For twelve visits at 60 µas on B, the forecast rises from 52% at 0.4 Jupiter masses to 97% at 0.8. At 100 µas the corresponding values are 15% and 69%. Publish the recovery curve at the achieved errors. An uninformative c measurement cannot establish a satellite.')
    y=para(y+15,'Fit the known system and three alternatives allowing another body on A, on B, or on both. Require improvement over the known system, stability against calibration and orbit choices, and support for the host. Report a candidate or a conditional limit when these checks do not agree.',pt=9.,lead=13)
    end(y)
def checklist():
    y=begin(6,'Before submission','From a draft to an application',
        'Prepared on 30 December 2026. Check the calls and observing rules again before filing. No proposal has been submitted and no telescope time has been allocated.')
    y=note(y,'Calls and dates','The regular Period 118 deadline has passed. ESO expects to announce FTC 118A in February 2027 for May–August. Later dates here are planning assumptions. Instrument access, available hours, deadlines and future monitoring rules are unconfirmed. Do not assume a later Fast Track channel will offer the requested setup.',True)
    y=sec(y+17,'Checks for the investigators')
    lines=[
      ('01','Refresh the evidence','Check the six 2026 CD epochs as they become public. Verify the night overlap, image quality, updated phase and the usefulness of new K spectra. Recheck both fields in the ESO archive.'),
      ('02','Resolve programme overlap','Review the actual GTO and survey lists. Seven GRAVITY+ targets in the P118 file were unspecified. Check relevant approved programmes and declare any connected applications.'),
      ('03','Rebuild the observation','Update absolute positions, proper motions and relative orbits. Verify pointing, slit placement, saturation, hour angles, delay lines, calibration and full execution times in the live tools.'),
      ('04','Complete the personal fields','Add the investigator roster, expertise, responsibilities, relevant publications and related awards. The PI should verify the scientific text, anonymity and the call’s disclosure requirements.'),
      ('05','Use one attachment per application','Open the matching Markdown form and add the corresponding two-page science PDF in p1. Keep this guide and all working tables outside the anonymous science attachment.')]
    for num,title,detail in lines:
        text(M,y+9,num,9.4,'Heavy',TEAL)
        text(M+28,y+9,title,9.55,'Heavy',NAVY)
        y=para(y+14,detail,M+28,L-28,pt=8.85,lead=12.9)+11
    y=sec(y+4,'Official links and primary literature')
    for title,url,note0 in [
      ('ESO calls','https://www.hq.eso.org/sci/publications/announcements/sciann17816.html','Fast Track timing announcement for Period 118'),
      ('ESO p1 help','https://www.eso.org/sci/observing/phase1/p1intro/p1_help.html','Required fields, template and two-page limit'),
      ('CRIRES+ manuals','https://www.eso.org/sci/facilities/paranal/instruments/crires/doc.html','Current instrument instructions and templates'),
      ('GRAVITY manuals','https://www.eso.org/sci/facilities/paranal/instruments/gravity/doc.html','Dual-field sequence and Dark Hole constraints'),
      ('Hoy et al. 2026','https://doi.org/10.1038/s41586-026-10751-w','Reported CD−35 2722 B exosatellite'),
      ('Public orbit archive','https://github.com/kevinmhoy/Nature_Hoy-2026/tree/fd648c9d06069b0d3f45415f27a15a39435c8e8c','Reference waveform and two-orbit alternative'),
      ('Kral et al. 2026','https://doi.org/10.1051/0004-6361/202557127','HD 206893 candidate and published observations'),
      ('Hinkley et al. 2023','https://doi.org/10.1051/0004-6361/202244727','Discovery of c and companion contrasts'),
      ('Pourré et al. 2024','https://doi.org/10.1051/0004-6361/202449507','High-contrast performance and fibre placement')]:
        y=link(y+5,title,url,note0)-3
    y=para(y+3,'Open the accompanying README for input sources, controls, version information and reproduction instructions. The links in the left column open the relevant source.',pt=8.5,lead=12,col=GRAY)
    end(y)
if __name__=='__main__':
    dest=D/'tmp/pdfs/guide.pdf'
    dest.parent.mkdir(exist_ok=True,parents=True)
    c=Canvas(str(dest),pagesize=A4,invariant=1)
    c.setAuthor('Observing programme preparation')
    c.setTitle('Exosatellite candidates | Observation planning notes')
    for item in (start,cdpage,hdpage,exposure,limits,checklist):item()
    c.save()
    import shutil
    (D/'output/pdf').mkdir(parents=True,exist_ok=True)
    shutil.copyfile(dest,D/'output/pdf/guide.pdf')
