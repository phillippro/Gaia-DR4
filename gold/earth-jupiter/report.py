"""Regenerate the English research note from the released tables in results/."""
from pathlib import Path
import os, math
os.environ.setdefault('SOURCE_DATE_EPOCH','1798416000')
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
import pandas as pd, numpy as np

fonts=Path(os.getenv("LATO_DIR","/usr/share/fonts/truetype/artifacts/lato"))
for k,options in [('L',['Lato_400Regular.ttf','Lato-Regular.ttf']),('B',['Lato_700Bold.ttf','Lato-Bold.ttf'])]:
    path=next((p/n for p in [fonts,Path('/usr/share/fonts/truetype/lato')] for n in options if (p/n).is_file()),None)
    if path is None:raise FileNotFoundError('Set LATO_DIR to the directory with Lato Regular and Bold TTFs')
    fm.registerFont(TTFont(k,str(path)))
W,H=A4; left=43;right=W-43;wd=right-left
ink='#102D40';muted='#456174';accent='#00756C';rust='#A44423';wash='#E7F5F1';pale='#F1F5F7';line='#CDDBE2'
pdf=canvas.Canvas('Gaia_DR4_Earth_Jupiter_v1.pdf',pagesize=A4,pageCompression=1,invariant=1)
pdf.setTitle('Is the gap inside Jupiter unusual? | Gaia DR4, Hipparcos and the California Legacy Survey')
pdf.setCreator('ReportLab | gold/earth-jupiter/report.py')
pdf.setSubject('Multi-planet injection and recovery on 490 observed schedules')
pdf.setAuthor('Gaia-DR4 research repository')
def tx(x,y,text,size=11,font='L',c=ink,align='l'):
    text=str(text)
    assert all(ord(a) in fm.getFont(font).face.charWidths for a in text),text
    width=fm.stringWidth(text,font,size)
    x=x-({'l':0,'c':.5,'r':1}[align])*width
    assert x>=20 and x+width<=W-20,(text,x,width)
    pdf.setFillColor(HexColor(c));pdf.setFont(font,size);pdf.drawString(x,H-y,text)
def ln(x,t,z,b,col=line,lw=.7):
    pdf.setLineWidth(lw);pdf.setStrokeColor(HexColor(col));pdf.line(x,H-t,z,H-b)
def box(x,y,w,h,col):
    pdf.setFillColor(HexColor(col));pdf.rect(x,H-y-h,w,h,fill=1,stroke=0)
def para(y,s,size=11.3,lead=15.6,x=left,width=wd,col=ink,font='L',end=None):
    lines=[];l=''
    for word in s.split():
        if fm.stringWidth((l+' '+word).strip(),font,size)>width:lines.append(l);l=''
        l=(l+' '+word).strip()
    lines.append(l)
    for i,l in enumerate(lines):tx(x,y+i*lead,l,size,font,col)
    bottom=y+(len(lines)-1)*lead
    if end and bottom>end:print('check overflow',page,round(bottom,1),end,s[:44])
    return bottom
def sub(y,s):tx(left,y,s,15,'B')
def label(y,s):tx(left,y,s,9,'B',accent)
def begin(n,section,title,desc):
    global page
    page=n
    box(left,28,18,4,accent)
    tx(left+26,34,'GAIA DR4    /    '+section.upper(),9,'B',accent)
    tx(right,34,'28 DEC 2026     •     RESEARCH NOTE',9,'B',muted,'r')
    ln(left,46,right,46)
    tx(left,88,title,26 if len(title)<39 else 24,'B')
    para(114,desc,12.3,16.3,col=muted,end=149)
    ln(left,797,right,797)
    tx(left,815,'GOLD     /     Gaia DR4   +   Hipparcos   +   California Legacy Survey',9,'B',muted)
    tx(right,815,str(n)+'   /   6',9,'B',muted,'r')
def call(y,h,title,s,col=accent):
    box(left,y,wd,h,wash if col==accent else '#FBF1EA');box(left,y,3,h,col)
    tx(left+14,y+21,title,12,'B',col)
    para(y+40,s,10.9,14.6,left+14,wd-28,col=ink,end=y+h-10)
def table(y,widths,header,rows,step=25,sz=10.6,bold=None):
    assert abs(sum(widths)-wd)<1.0
    for i,row in enumerate([header]+rows):
        yy=y+i*step
        if i==0:box(left,yy,wd,step,ink)
        elif i==bold:box(left,yy,wd,step,wash)
        elif i%2==0:box(left,yy,wd,step,pale)
        x=left
        for j,(width,cell) in enumerate(zip(widths,row)):
            font='B' if i==0 or j==0 or i==bold else 'L'
            fs=sz-.7 if i==0 else sz
            if fm.stringWidth(str(cell),font,fs)>width-10: print('check column',page,cell,width)
            tx(x+(7 if j==0 else width-7),yy+step*.5+3.5,cell,fs,font,'#FFFFFF' if not i else (accent if i==bold else ink),'l' if j==0 else 'r')
            x+=width
    ln(left,yy+step,right,yy+step)
def ci(x0,x1,y,vals,col,scale=lambda x:x):
    a,b,m,d,e=[x0+scale(v)*(x1-x0) for v in vals]
    ln(a,y,e,y,col,1.2);ln(b,y,d,y,col,4)
    for x in [a,e]:ln(x,y-3,x,y+3,col,1.0)
    pdf.setFillColor(HexColor(col));pdf.setStrokeColor(HexColor('#ffffff'));pdf.setLineWidth(.9)
    pdf.circle(m,H-y,4.3,fill=1,stroke=1)
def ints(row,k):return [row[k+'_'+s] for s in ('025','16','50','84','975')]
def link(x,y,text,url,fs=9.8):
    tx(x,y,text,fs,'B',accent)
    w=fm.stringWidth(text,'B',fs);ln(x,y+2,x+w,y+2,'#91BEB8',.5)
    pdf.linkURL(url,(x,H-y-4,x+w,H-y+10),relative=0,thickness=0)
def read(f):return pd.read_csv('results/'+f+'.csv',dtype={'name':str})
est=read('estimates').set_index('case')
r=est.loc['baseline']
assert abs(r.R_50-5.157)<.001 and len(est)==28
begin(1,'Occurrence','Is the gap inside Jupiter unusual?',
      'Among stars with a Jupiter analogue, the data allow many systems to lack a giant planet at 1–4 au. The Solar System is consistent with that population.')
label(166,'THE TWO PLANET CLASSES')
table(179,[198,140,171],['At least one planet','Semimajor axis','True mass in Jupiters'],
      [['A    Inner giant','1 to <4 au','0.1 to <13'],['B    Jupiter analogue','4 to <8 au','0.3 to <3']],24)
para(270,'Jupiter places the Sun in B. Mars falls well below A’s mass threshold. This definition leaves 4–5.2 au outside the inner interval and cannot test the absence of super-Earths or Neptunes.',10.7,14.2,col=muted,end=301)
sub(321,'How often is there an inner giant?')
tx(left,342,'R = P(A | B) / P(A | no B)      •      R = 1 means equal occurrence in the two groups.',11,'B',muted)
x0=202;x1=418
for v in (0,.25,.5,.75,1):
    x=x0+v*(x1-x0);ln(x,361,x,451);tx(x,465,'%.0f%%'%(100*v),8.7,'L',muted,'c')
for i,(k,s,c) in enumerate([('A_given_B','With a Jupiter analogue',accent),('A_without_B','Without a Jupiter analogue',ink),('gap','No inner giant, given B',rust)]):
    y=374+32*i
    tx(left,y+3.5,s,10.5,'B',c);v=ints(r,k)
    ci(x0,x1,y,v,c)
    tx(right,y+3.5,'%.1f%%   [%.1f, %.1f] '%(100*v[2],100*v[0],100*v[4]),10.6,'B',c,'r')
para(486,'Points mark medians. Thick and thin intervals enclose 68% and 95% of the posterior. The last row is the complement of the first. All estimates condition on the survey selection and recovery model.',9.9,13.5,col=muted,end=507)
call(523,102,'R = 5.16    |    68% interval 3.00–7.89    |    95% interval 1.50–11.20',
     'The 490-star sample favors an association. Only two systems clearly satisfy both definitions, with a third near the boundaries. For 193 stars within 10% of a solar mass, R falls to 3.38 (0.55–9.33). A prior centered on equal odds also brings unity inside the full-sample interval.')
sub(659,'Two different senses of rarity')
para(682,'Given a Jupiter analogue, the estimated probability of no inner giant is 47.5% (10.9–83.0%). Among all stars modeled here, only 1.74% (0.36–4.31%) have B without A, largely because B itself has an estimated frequency of 3.87% (1.67–7.35%).',end=730)
para(750,'The second number describes two broad planet classes. It imposes no requirement for Earth, Saturn, low eccentricities, coplanarity or other features of the Solar System.',10.7,14.5,col=muted,end=780)
pdf.showPage()

begin(2,'Data and classifications','Which systems carry the result?',
      'The comparison starts from the California Legacy Survey (CLS) target list, so stars with no published planet contribute to the denominator.')
sub(160,'From 719 survey stars to 490 joint time series')
para(182,'Of 719 CLS stars, 546 meet the mass and gravity cuts of 0.6–1.4 solar masses and log g > 3.9. The identification checks retain 493. Requiring at least 13 usable Gaia transits leaves 490, each with Hipparcos intermediate astrometry. The 56 omitted stars remain outside this inference.',end=223)
table(239,[166,113,230],['Data stream','Measurements','Treatment'],
      [['CLS velocities','84,375','237 duplicate rows removed'],['Gaia DR4 along-scan','36,501','One additional outlier removed'],['Hipparcos 2 scans','51,185','28 geometry edits and 132 rejections']],23.5)
para(352,'The median RV span is 21.6 years. For 52 stars, 61 CLS orbits have reported minimum mass below 13 Jupiters and separation from 1 to <8 au. The joint search recovers 58 periods. Seven hosts have more than 50% probability of a detected B after mass fitting.',10.9,14.8,end=390)
sub(419,'Seven likely outer hosts')
f=read('flexible_orbits');z=read('memberships').set_index('name');w=read('windows').set_index('name')
rows=[]
for name in ['114783','141399','4203','134987','136925','13931','154345']:
    group=f[f.name==name].sort_values('a50')
    a=group.iloc[0];b=group.iloc[-1];v=z.loc[name]
    rows.append(['HD '+name,'%.2f'%w.loc[name,'M'],'%.2f / %.2f'%(a.a50,a.m50) if len(group)>1 else '—','%.2f / %.2f'%(b.a50,b.m50),'%.1f%%'%(100*(v.pB+v.pAB)),'%.1f%%'%(100*v.pAB)])
table(432,[87,68,108,110,67,69],['Star','Star mass','Inner a / m','Outer a / m','B weight','AB weight'],rows,22,10.3,bold=3)
para(626,'Stellar masses are in solar units. Each orbit lists the median semimajor axis in au and mass in Jupiter units. Weights describe detected membership before completeness correction. HD 136925 is a CLS candidate. A dash means no matched inner giant. Values rounded to 100% remain conditional on the fit.',9.9,13.3,col=muted,end=668)
call(683,96,'HD 4203 is the main boundary case',
     'Its outer planet has a fitted mass of 2.69 Jupiter masses (68% interval 2.42–3.26) at 7.21 au. Only 70.3% of joint draws qualify. Across all stars the detected weights sum to 38.00 for A alone, 4.18 for B alone and 2.70 for both.',rust)
pdf.showPage()

begin(3,'Injection and recovery','How often does a pair look single?',
      'Only 22.0% of injected A+B systems yield two matched periods. In 48.3% of trials the search finds the inner giant alone, hiding the outer companion.')
label(161,'RECOVERY OF 188,160 INJECTED PAIRS')
rc=read('recovery');q=rc[rc.method=='recovered'].set_index('state')
xp=left
for i,(key,s,c) in enumerate([('first','A alone',accent),('second','B alone','#637F93'),('both','Both',ink),('neither','Neither','#DEE7EC')]):
    val=q.loc[3,key]/q.loc[3,'n'];width=wd*val
    box(xp,177,width-.9,39,c)
    tx(xp+width/2,201,'%.1f%%'%(100*val),10 if i==1 else 12,'B',ink if i==3 else '#FFFFFF','c')
    tx(xp+width/2,231,s,9.4,'B',muted,'c');xp+=width
sub(271,'Each target has its own recovery matrix')
rows=[]
for k,desc in [(1,'A only'),(2,'B only'),(3,'A + B, nearly coplanar'),(5,'A + B, independent poles')]:
    h=q.loc[k]
    rows.append([desc]+[f'{int(h[x]):,}' if k not in (1,2) or j in (0,k) else '—' for j,x in enumerate(['neither','first','second','both'])])
table(286,[181,85,83,81,79],['Injected truth','Neither','Only A','Only B','Both'],rows,25,bold=3)
para(431,'Each row contains 384 realizations per star. Dashes denote impossible true matches. The search counts periods agreeing to within 15%, and each recovered planet requires a distinct peak. No injected period is supplied to the search.',10.6,14.6,col=muted,end=469)
sub(493,'Why single-planet completeness is insufficient')
para(516,'An isolated A is recovered 72.5% of the time and an isolated B 43.6%. Their product, 31.6%, exceeds the measured 22.0% pair recovery. This comparison mixes signal interference, differences between stars and the spacing cuts used for pairs. The likelihood uses the paired trials directly.',end=570)
para(592,'With the same score threshold, RV screening alone recovers 20.5% of pairs. Adding astrometry raises this to 22.0%. Tightening the allowed period error to 10% reduces joint recovery to 18.6%. The two searches have different false-trigger rates, so this comparison cannot establish the gain at fixed purity.',end=653)
call(674,105,'Where the completeness correction ends',
     'Among 438 stars without eligible CLS signals, 19 trigger (4.34%). Null simulations on these same stars trigger in 1,661 of 168,192 trials (0.99%). Real triggers may include unmodeled companions. The analysis admits only CLS-matched peaks and assumes correct identification after vetting. This residual mismatch limits the inference.',rust)
pdf.showPage()

begin(4,'Robustness','How strong is the association?',
      'The main estimate is sensitive to the prior and to individual hosts. Changing orbital inclinations, the period tolerance or the injected mass distribution has a smaller effect.')
label(162,'R BY ANALYSIS CHOICE     /     LOGARITHMIC SCALE')
x0=230;x1=430
scale=lambda x:math.log(x/.25)/math.log(18/.25)
for v in [.25,.5,1,2,4,8,16]:
    x=x0+(x1-x0)*scale(v);ln(x,182,x,452,rust if v==1 else line,1 if v==1 else .5)
    tx(x,467,'%g'%v,9,'B' if v==1 else 'L',rust if v==1 else muted,'c')
tx(right,163,'Median   [95% interval]',9,'B',muted,'r')
for i,(k,s) in enumerate([('baseline','All 490 stars'),('early_bright','Early, bright selection (338)'),('solar_mass','Solar mass ±10% (193)'),('no4203','Omit HD 4203'),('no114783','Omit HD 114783 or HD 141399'),('metallicity','Fixed metallicity dependence'),('lower_masses','Favor lower injected masses'),('independent_poles','Independent orbital poles'),('tight_period','10% period match'),('skeptical','Prior centered on equal odds'),('solar_skeptical','Solar mass + equal-odds prior')]):
    c=accent if i==0 else rust if i in (2,9,10) else ink
    y=191+25*i;v=ints(est.loc[k],'R')
    tx(left,y+3.3,s,10.4,'B' if i in (0,2,9,10) else 'L',c)
    ci(x0,x1,y,v,c,scale)
    tx(right,y+3.3,'%.2f   [%.2f, %.2f]'%(v[2],v[0],v[4]),10.2,'B',c,'r')
para(488,'The vertical line marks R = 1. Thick segments show 68% intervals. Omitting either secure pair separately gives the same rounded result. The prior centered on equal odds assigns a standard normal distribution to logit P(A | B) minus logit P(A | no B).',10.1,13.6,col=muted,end=526)
sub(549,'Could an uncorrelated sample look like this?')
para(572,'Using half of the injections for calibration and half for simulated outcomes, we generated 1,000 surveys per case with P(B) = 4% and P(A | no B) = 10%. Each survey preserved the 490 observing schedules. These simulations assume perfect identification of matched signals.',10.9,14.9,end=614)
table(628,[98,110,105,90,106],['True R','Median fitted R','Zero pairs','95% coverage','Lower limit >1'],
      [['1','1.70','65.2%','93.3%','6.7%'],['5','5.08','12.1%','97.9%','61.5%']],23,10.3)
para(721,'Under R = 1, 53 of 1,000 surveys equaled or exceeded the observed posterior median of 5.157. Independent uniform priors on the three rates can inflate R when B hosts are scarce. This test does not simulate target selection or human vetting.',10.9,14.9,end=775)
pdf.showPage()

begin(5,'Solar System control','Would the survey recognize Jupiter?',
      'A search for periods recovers Jupiter in 63.3% of simulated Solar System views. It recovers both Jupiter and Saturn in just 253 of 188,160 views, or 0.13%.')
sub(161,'A one-solar-mass star on each observed schedule')
para(184,'We placed a synthetic Sun at each target distance and reused the measured times, scan directions, uncertainties and residual noise. Each schedule has 384 random viewing directions and orbital phases. The two planets share a mutual inclination of 1.25°.',end=229)
table(246,[107,133,145,124],['Injected body','Separation (au)','Mass in Jupiters','Eccentricity'],
      [['Jupiter','5.204','1.0000','0.0489'],['Saturn','9.583','0.2994','0.0565']],24)
sub(352,'Detection depends strongly on distance')
s=read('solar')
for i,(name,x) in enumerate([('Distance',left),('Stars',150),('Jupiter period recovered',180),('Both periods',right)]):
    tx(x,377,name,9.7,'B',muted,'r' if i in [1,3] else 'l')
ln(left,386,right,386)
for i,((key,g),description) in enumerate(zip(s.groupby(pd.cut(s.pc,[0,15,30,50,1000]),observed=True),['Up to 15 pc','15–30 pc','30–50 pc','Over 50 pc'])):
    y=407+i*32;n=g.n.sum();j=(g.J+g.both).sum()/n
    tx(left,y,description,10.5,'B');tx(150,y,len(g),10.5,'L',ink,'r')
    box(180,y-9,171,10,pale);box(180,y-9,171*j,10,accent)
    tx(394,y,'%.1f%%'%(100*j),10.5,'B',accent,'r')
    tx(right,y,f'{g.both.sum()} / {n:,}',10.5,'B',ink,'r')
ln(left,515,right,515)
para(534,'The distance bins also differ in cadence and velocity precision. Across all bins, Jupiter alone matched in 118,843 trials, Saturn alone in 949 and neither in 68,115. These are period matches. A match can be an alias and carries no requirement for a precise mass.',10.3,14.1,col=muted,end=569)
sub(598,'What this control tells us')
para(621,'Saturn lies outside both planet classes and near the search limit of 10 au. Its roughly 30-year period exceeds the median RV span, and fitting a drift absorbs part of a long orbit. A different search permitting astrometric detections without RV support could change its recovery rate.',11,15,end=671)
call(688,91,'The Solar System comparison has a narrow scope',
     'For the 193 solar-mass stars, P(no A | B) is 52.8% (7.0–91.4%). Among the 80 also within 0.10 dex of solar metallicity, HD 13931 is the only likely B host. We cannot infer the prevalence of exact Solar System analogues from those stars.')
pdf.showPage()

begin(6,'Method and sources','How the estimate was constructed',
      'The inference uses a joint period search, physical orbit fits for catalogue signals and a separate occurrence model. Its intervals are conditional on these choices.')
def block(y,title,s,end):
    tx(left,y,title,12.2,'B',accent)
    para(y+17,s,10.45,13.6,end=end)
block(155,'01    Astrometry and velocities',
      'We transformed Hipparcos scans onto the Gaia J2017.5 tangent plane and applied the repository frame calibration and a perspective correction. The fit shares five astrometric parameters and allows Hipparcos offsets and drift with 1 mas and 0.25 mas/yr prior widths. Added floors are 0.6 mas for Hipparcos and 0.035 mas for Gaia (0.070 at G < 6). We use HGCA for identification, distance and systemic velocity. Its proper motions receive no extra likelihood term.',248)
block(262,'02    Signal search and noise',
      'Each spectrograph has an offset and jitter. The model fits an RV slope, published curvature where applicable and nuisance templates for other known signals. It downweights large residuals. We injected Keplerian motion into residuals with random signs by 60-day block and 0.25 extra standard deviations of white noise. At each of three successive peaks, the RV improvement in chi-square must reach 22 and the sum of RV and astrometric improvements must reach 55, with the latter contribution capped at 45.',350)
block(369,'03    Planet populations and orbit fits',
      'Mass and semimajor axis are log-uniform in each box. Eccentricities follow Beta(0.867, 3.03) truncated at 0.75. Pairs have isotropic reference planes, 3° Rayleigh mutual inclinations, noncrossing radial ranges and spacing above 3.46 mutual Hill radii. This is a geometric filter. We used fixed CLS ephemerides and isotropic poles for initial mass estimates, then refit 15 orbits in 12 influential systems with floating elements and stellar mass uncertainty. Local fits can miss other period modes.',456)
block(475,'04    Four possible host states',
      'Write b = P(B), p = P(A | B), q = P(A | no B). The weights for neither, A only, B only and both are (1−b)(1−q), (1−b)q, b(1−p) and bp. For each star, multiply its recovery matrix by these weights and take the likelihood of the observed state. Independent uniform rate priors, 32,768 Sobol points and 256 imputations of detected membership give the posterior. R is computed draw by draw. The response model counts correct period matches and omits mass errors in the injected recoveries.',562)
block(581,'05    Selection and interpretation',
      'The early, bright subset uses pre-2005 Keck visits, G < 8, color and absolute-magnitude cuts and seven exclusions. The metallicity test fixes a common slope of 1.5 dex per dex in base-10 log odds. Neither test reconstructs why a target received RV follow-up. Model choices and thresholds were explored on these data. An independent, uniformly selected sample with full candidate vetting is needed to establish the size of the association.',660)
ln(left,672,right,672)
label(693,'SOURCES AND REPRODUCTION     /     CLICK TO OPEN')
base='https://github.com/phillippro/Gaia-DR4/'
for k,(a,u,b,v) in enumerate([
 ('Rosenthal et al. • CLS I','https://arxiv.org/abs/2105.11583','CLS I orbital tables and velocities','https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953'),
 ('ESA • Hipparcos 2 intermediate data','https://www.cosmos.esa.int/web/hipparcos/hipparcos-2','Brandt et al. • Hipparcos scan reconstruction','https://arxiv.org/abs/2109.06761'),
 ('Brandt • HGCA EDR3','https://arxiv.org/abs/2105.11662','Li & Zhu • Selection of CLS targets','https://arxiv.org/abs/2603.01534'),
 ('AIP • Gaia DR4 epoch data','https://gaia.aip.de/','Gaia transit extraction and matching audit',base+'blob/dfa87ea4d382a6dfe0c56d2bd5fdddfce44e1605/gold/snowline/rv_feasibility/METHODS.md'),
 ('Analysis code and replay instructions',base+'tree/main/gold/earth-jupiter','All 28 fits and posterior intervals',base+'blob/main/gold/earth-jupiter/results/estimates.csv')]):
    link(left,710+16*k,a,u,9.7);link(281,710+16*k,b,v,9.7)
pdf.showPage();pdf.save()
