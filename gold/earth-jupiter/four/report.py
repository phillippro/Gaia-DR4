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

import reportlab
fonts=Path(reportlab.__file__).parent/'fonts'
for k,n in [('L','Vera.ttf'),('B','VeraBd.ttf')]:fm.registerFont(TTFont(k,str(fonts/n)))
W,H=A4; left=43;right=W-43;wd=right-left
ink='#102D40';muted='#456174';accent='#00756C';rust='#A44423';wash='#E7F5F1';pale='#F1F5F7';line='#CDDBE2'
pdf=canvas.Canvas('Gaia_DR4_Earth_Jupiter.pdf',pagesize=A4,pageCompression=1,invariant=1)
pdf.setTitle('Inner giants and super-Earths around Jupiter analogues | Gaia DR4, Hipparcos and the California Legacy Survey')
pdf.setCreator('ReportLab | gold/earth-jupiter/four/report.py')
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
def para(y,s,size=10.65,lead=15.1,x=left,width=wd,col=ink,font='L',end=None):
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
    tx(left,88,title,min(25,wd*100/fm.stringWidth(title,"B",100)),'B')
    para(114,desc,11.7,16.1,col=muted,end=149)
    ln(left,797,right,797)
    tx(left,815,'GOLD     /     Gaia DR4   +   Hipparcos   +   California Legacy Survey',9,'B',muted)
    tx(right,815,str(n)+'   /   8',9,'B',muted,'r')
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
def read(f):return pd.read_csv('four/results/'+f+'.csv',dtype={'name':str})
arms=['G','HG','GR','HGR']
names=['Gaia','Hipparcos + Gaia','Gaia + CLS RV','All three']
PER=read('performance').set_index(['case','arm'])
SE=read('small_equal_performance').set_index(['band','arm'])
R=read('rates').query('classification=="y" and case=="exact"').set_index(['arm','prior'])
S=read('small_equal_rates').set_index(['case','arm','prior'])
PP=read('forecast')
def ciR(v):return f'{v.R50:.2f}  [{v.R025:.2f}, {v.R975:.2f}]'
def pct(x,n=2):return f'{x*100:.{n}f}%'
def end():pdf.showPage()
def dot(x,y,col,r=3.4):
    pdf.setFillColor(HexColor(col));pdf.circle(x,H-y,r,fill=1,stroke=0)
def bullets(y,title,s,limit):
    tx(left,y,title,12.1,'B',accent)
    para(y+20,s,end=limit)
def graph(y,values,labels,mx,ticks):
    x=195;w=288
    for t in ticks:
        u=x+t*w/mx/100
        ln(u,y-14,u,y+29*(len(labels)-1)+12)
        tx(u,y+29*(len(labels)-1)+28,str(t)+'%',9,'L',muted,'c')
    for i,(a,b) in enumerate(zip(labels,values)):
        t=y+i*29
        tx(left,t+3,a,10.4,'B')
        box(x,t-6,b*w/mx,12,accent if i%2 else '#64869A')
        tx(right,t+3,pct(b,3),10.3,'B',accent if i%2 else ink,'r')
np.testing.assert_array_equal([PER.loc['exact',a].pair_n for a in arms],[748,8064,54749,57282])
np.testing.assert_array_equal([SE.loc['compact',a].joint_n for a in arms],[0,0,4742,4755])
assert round(R.loc['HGR','centered'].R50,2)==2.92 and round(S.loc['compact','HGR','centered'].R50,2)==.91
begin(1,'System architecture','Inside a Jupiter analogue',
      'Is an inner giant or a super-Earth more common when a star hosts an outer Jupiter? We compare two mass ranges on 490 California Legacy Survey stars.')
label(174,'JOINT RECOVERY OF TWO GIANT PLANETS    /    294,000 INJECTED PAIRS PER ARM')
graph(207,[PER.loc['exact',a].both for a in arms],names,.20,[0,5,10,15,20])
para(351,'Each trial uses the same orbits and shared noise draws across the four data combinations. Both false-alarm criteria are set to 1%. Recovery requires two distinct period matches.',10.1,14.3,col=muted,end=386)
call(402,101,'Hipparcos adds most when velocities are missing',
     'The longer astrometric baseline raises joint recovery by 2.49 percentage points, a factor of 10.8. When the CLS radial velocities (RVs) are already available, the gain is 0.86 points, or 4.6% relative. Most of the extra sensitivity is to the outer orbit.')
bullets(538,'Inner giants show a tentative positive association',
        'With all three data sets, the ratio of occurrence rates is 6.45 under flat rate priors and 2.92 under a prior centered on equal odds. The latter 95% interval spans 0.79 to 6.84. Two secure class assignments and one boundary case drive the result.',614)
bullets(647,'For super-Earths, both signs remain possible',
        'Only 5.39% of the injected 1–100 day super-Earth and Jupiter pairs pass both tests. No observed pair qualifies. A twofold enhancement would still give zero recovered pairs in about 65% of surveys under the example rates on page 4.',717)
para(749,'The Solar System is consistent with the data. Even with enhanced occurrence, many Jupiter hosts can lack an inner giant.',10.7,15,font='B',end=784)
end()

begin(2,'Detection experiment','What does Hipparcos add?',
    'G denotes Gaia DR4, H adds Hipparcos 2 and R adds CLS velocities. The comparison measures period recovery under the fitted noise model.')
label(168,'MATCHED 1% FALSE-ALARM RATES    /    GIANT PLANETS')
rows=[]
for a in arms:
    r=PER.loc['exact',a]
    rows.append([a,pct(r.A_rec),pct(r.B_rec),pct(r.J_only),f'{int(r.pair_n):,}',pct(r.both,3)])
table(183,[56,84,84,89,100,96],['Arm','A alone','B alone','J alone','Both (n)','Both (%)'],rows,bold=4)
para(329,'A is a 0.1–13 Jupiter-mass planet at 1–4 au. B is a 0.3–3 Jupiter-mass planet at 4–8 au. J fixes the mass, axis and eccentricity to Jupiter’s values around each observed star. The first three columns use isolated injections. Both refers to A and B together.',10.35,14.4,col=muted,end=386)
sub(414,'Paired change in double recovery')
table(430,[133,82,77,86,131],['Comparison','Gained','Lost','Net (pp)','95% interval (pp)'],
      [['HG minus G','7,839','523','+2.488','+2.284 to +2.701'],['HGR minus GR','4,630','2,097','+0.862','+0.733 to +0.993']],sz=10.2)
para(528,'The 5,000 bootstrap resamples keep all trials of each star together. With RVs the gain is 1.27 percentage points within 30 pc and 0.34 farther out. Without RVs it is 3.75 and 0.88 points. The intervals omit uncertainty in the orbit and noise distributions.',end=589)
call(608,102,'Why the second false-alarm test matters',
     'Using the noise-only threshold again after a circular subtraction promotes 27.1% of single planets to pairs in HGR. Re-fitting the dominant signal and calibrating on single planets brings that rate to 1%. Apparent recovery falls from 23.65% to 19.48%.',rust)
para(739,'With giant-planet cuts frozen before validation, the four blank trigger rates range from 0.990% to 1.057% and false pair rates from 0.947% to 1.020%. HGR recovers 19.43% and GR 18.61%.',10.3,14.8,col=muted,end=783)
end()

begin(3,'Inner giants','Association depends on the prior',
      'For inner class X, let p = P(X | B), q = P(X | no B) and R = p / q. Values above unity mean enhanced occurrence. Values below unity mean a deficit. Here the table uses X = A.')
label(169,'GIANT OCCURRENCE RATIO    /    MEDIAN AND CENTRAL 95% CREDIBLE INTERVAL')
table(184,[58,90,176,185],['Arm','Pair weight','Flat rates','Equal-odds prior'],
      [[a,f"{R.loc[a,'flat'].AB:.2f}",ciR(R.loc[a,'flat']),ciR(R.loc[a,'centered'])] for a in arms],bold=4,sz=10.5)
para(331,'Pair weight sums the probabilities of membership after period matching. In G and HG the outer class has only 0.00 and 0.03 total detected weight. The large flat-prior medians there reflect an almost unconstrained p divided by a small q.',10.4,14.4,col=muted,end=384)
label(408,'HGR    /    POSTERIOR INTERVALS ON A LOGARITHMIC AXIS')
x0,x1=204,532
def pos(v):return x0+(x1-x0)*np.log(v/.1)/np.log(200)
for v in [.1,.2,.5,1,2,5,10,20]:
    ln(pos(v),431,pos(v),543,rust if v==1 else line,1.5 if v==1 else .6)
    tx(pos(v),560,str(v),9,'L',muted,'c')
for i,(name,row) in enumerate([('Giant  /  flat',R.loc['HGR','flat']),('Giant  /  centered',R.loc['HGR','centered']),('1–100 d  /  flat',S.loc['compact','HGR','flat']),('1–100 d  /  centered',S.loc['compact','HGR','centered'])]):
    y=446+i*28;col=accent if i<2 else '#3E628D'
    tx(left,y+3,name,10.1,'B',col)
    ci(x0,x1,y,[row['R'+k] for k in ['025','16','50','84','975']],col,lambda v:np.log(max(.1,v)/.1)/np.log(200))
    if row.R025<.1:tx(x0-10,y+3,'<',9,'B',col)
para(585,'Dots mark medians. Thick and thin lines show 68% and 95% intervals. The lower end for short-period super-Earths under flat priors is 0.078. The vertical line marks R = 1.',9.8,14,col=muted,end=619)
bullets(649,'Which systems move the result?',
        'HD 114783 and HD 141399 qualify in both RV arms. HD 4203 lies near the outer mass boundary. Its pair weight rises from 0.47 to 0.77 with Hipparcos. With common external classifications, the flat-prior medians are 6.21 and 6.23. Most of the change in R comes from classifying orbits.',734)
para(754,'Removing either secure pair gives R = 2.09 [0.48, 5.80] under the centered prior. A population contrast alone cannot identify a formation or dynamical mechanism.',10.1,14.5,col=muted,end=785)
end()
begin(4,'Super-Earths','A null result with little power',
      'We define S by true mass, 2–10 Earth masses, and test three orbital ranges separately. No radius cut or composition is implied. The outer companion is still B at 4–8 au.')
label(168,'TWO PERIOD MATCHES    /    88,200 S + B INJECTIONS PER RANGE AND ARM')
bands=['compact','temperate','gap']
short=['1–100 days','100 d to 1 au','1–4 au']
rows=[[name]+[pct(SE.loc[k,a].joint,3) for a in arms]+[pct(SE.loc[k,'HGR'].pair_chance,3)] for name,k in zip(short,bands)]
table(183,[115,69,70,74,78,103],['Inner range','G','HG','GR','HGR','Chance (HGR)'],rows,sz=10.1)
para(306,'The chance column pairs the correctly recovered outer signal in B-only tests with an unrelated inner period. At 1–4 au, 170 apparent matches in 88,200 injections are close to the 135 chance matches in 73,500 controls. R is effectively unconstrained there.',10.3,14.4,col=muted,end=365)
sub(386,'Short-period systems')
table(402,[62,91,177,179],['Arm','Both (n)','R, flat rates','R, centered'],
      [[a,f"{int(SE.loc['compact',a].joint_n):,}",ciR(S.loc['compact',a,'flat']),ciR(S.loc['compact',a,'centered'])] for a in arms],sz=10.2,step=23,bold=4)
para(540,'The RV arms match one compact CLS signal in each of nine stars. After approximate inclination weighting, the total is 5.92. None also has a matched B. Hipparcos gains 83 trials and loses 70, a net +0.015 percentage points [-0.015, +0.046].',end=598)
call(615,96,'How often would we recover zero compact pairs?',
     'Assume P(B) = 4% and P(S | no B) = 20%. For R = 0.5, 1, 2 and 3, zero pairs have probabilities of 90%, 81%, 65% and 53% respectively. Even a twofold enhancement yields only 0.42 expected pairs across the observed schedules.',rust)
para(737,'The 100-day to 1-au search has some sensitivity but no matched CLS inner signal. Hard minimum-mass labels give R = 0.90 [0.17, 2.54] for compact planets under the centered prior. Both enhancement and suppression remain plausible.',10.2,14.3,col=muted,end=783)
end()
begin(5,'Solar comparison','How unusual is the Solar System?',
      'The Sun has a B companion and lacks both A and S as defined here. The relevant comparison is with other B hosts. Counting all stars would mix the inner gap with the rarity of B itself.')
label(170,'PROBABILITY OF NO INNER GIANT GIVEN B    /    HGR, CENTRAL 95% INTERVALS')
sens=read('sensitivity').set_index(['case','prior'])
rows=[]
for a,z in [('All 490',R),('Sun-like 193',sens)]:
    for b in ['flat','centered']:
        r=z.loc['HGR' if a=='All 490' else 'Sun_like',b]
        rows.append([a,b,pct(r.gap50,1),pct(r.gap025,1)+' to '+pct(r.gap975,1),ciR(r)])
table(186,[98,83,75,109,144],['Sample','Prior','Gap','Interval','R for A'],rows,sz=9.8)
para(334,'Sun-like means a stellar mass of 0.90–1.10 solar masses. The two priors yield quite different gap probabilities. Under flat priors only 4.4% of the full-sample posterior places the gap below 10%. The narrower stellar sample allows R = 1 under both priors.',end=397)
bullets(428,'Enhancement and rarity are different questions',
        'Under the centered prior, p is 29.3% and q is 10.1% for inner giants. Even a threefold contrast would leave about seven in ten Jupiter hosts without an inner giant. The giant and super-Earth analyses have separate selection functions. Their gap probabilities cannot be multiplied to estimate the joint architecture.',528)
bullets(555,'A Jupiter–Saturn control',
        'We put Jupiter and Saturn at 5.204 and 9.583 au around each CLS star and vary orientation and phase. HGR recovers Jupiter in 74.66% of 98,000 tests but both periods in just 26. The search stops at 10 au and the baseline limits Saturn. This is a diagnostic of the search near its edge.',644)
call(667,103,'What would count as evidence of a rare gap?',
     'Use P(no A | B) < 10% as an illustrative threshold. In 14,330 targets, if the true gap is 5%, the chance of crossing the one-sided 3-sigma threshold is only 0.24% with HG or 1.44% with HGR. If the gap is 50%, the reverse test has 11.2% or nearly 100% power.')
end()
begin(6,'Survey forecast','Can nearby FGK stars settle it?',
      'The Hipparcos parent census supplies 14,330 color-matched dwarf candidates within 100 pc. We transfer the CLS responses by distance and color. These are conditional forecasts.')
label(166,'POWER FOR A ONE-SIDED 3-SIGMA ASSOCIATION TEST    /    INNER GIANTS')
def fc(arm,sel='100pc',band='main',q=.10,kind='c'):
    v=PP[(PP.arm==arm)&(PP.selection==sel)&(PP.band==band)&(PP.q==q)&(PP.matrix==kind)&(PP.test=='association')]
    return list(v.power3)
for ix,(tag,desc,col) in enumerate([('HG','Astrometry only','#64869A'),('HGR','With CLS-like RVs',accent)]):
    dot(57+ix*206,192,col,4)
    tx(68+ix*206,195,desc,10,'B',col)
for k in [0,25,50,75,100]:
    yy=367-k*1.47
    ln(left+50,yy,right,yy)
    tx(left+41,yy+3,str(k)+'%',9,'L',muted,'r')
for i,txt in enumerate(['0.5','2','3','5']):
    x=145+i*115
    for j,color in enumerate(['#64869A',accent]):
        val=fc(['HG','HGR'][j])[i]
        t=367-val*147
        box(x-35+39*j,t,32,367-t,color)
        tx(x-19+39*j,t-6,pct(val,1),8.2,'B',color,'c')
    tx(x,387,'R = '+txt,10,'B',ink,'c')
para(414,'Assume P(B) = 4% and q = 10%. At R = 5 the expected correctly identified pairs number 2.52 with HG and 28.15 with HGR. Using raw flags, including aliases, lowers HG power from 23.0% to 15.6%. Neither scenario captures every source of contamination.',10.35,14.5,col=muted,end=467)
br=read('expanded').query('N==15249 and test=="association" and cuts=="frozen" and band=="giants"')
broad=[[a+' broad FGK','15,249']+[pct(t,1) for t in br[(br.arm==a)&(br.R>1)].power3] for a in ['HG','HGR']]
table(475,[154,75,89,96,95],['Design','Stars','R = 2','R = 3','R = 5'],
      [[name,n]+[pct(p,1) for p in fc(a,s)[1:]] for name,n,a,s in [('HG within 50 pc','4,683','HG','50pc'),('HG tighter sequence','12,086','HG','tight'),('HGR within 50 pc','4,683','HGR','50pc'),('HGR half sample',format(int(PP[PP.selection=="half"].N.iloc[0]),","),'HGR','half')]]+broad,step=20,sz=9.6)
call(626,91,'The compact super-Earth test needs a different survey',
    'At q = 25% the 14,330-star HG design has zero recovered compact pairs. Even universal CLS-like RV coverage yields just 3.9% power for R = 2 and 19.5% for R = 3. Such RV coverage is hypothetical.',rust)
para(745,'We use frozen cuts and 50,000 surveys per case. The broad sample assigns the extra early F stars to the adjacent color bin. With the exact 1% cuts, broad HGR power for R = 3 is 81.4% for giants and 25.5% for compact super-Earths.',9.8,14,col=muted,end=784)
end()
begin(7,'Methods','From epoch data to occurrence',
      'The CLS selection contains 546 of 719 stars in the adopted mass and gravity range. Identity and astrometric checks leave 493 stars, of which 490 retain at least 13 Gaia epochs.')
bullets(174,'01    Observations and nuisance fits',
        'The analysis uses 36,501 Gaia DR4 along-scan transits, 51,185 Hipparcos 2 scans and 84,375 distinct RVs. The median RV span is 21.6 years. We fit the five astrometric parameters with perspective and relative-frame corrections, RV instrument offsets, jitter and trends. Known out-of-class signals are projected out. All arms share target selection and catalog information.',275)
bullets(303,'02    Shared realizations',
        'We resample residuals by flipping signs in 60-day blocks and adding 0.25 noise units of white scatter. Mass and semimajor axis are log-uniform within each box. Giant eccentricities follow Beta(0.867, 3.03) below 0.75. For S we use a Rayleigh scale of 0.08. Pair poles have a 3-degree Rayleigh offset from an isotropic plane. We reject crossing orbits and spacings below 3.46 mutual Hill radii. This is a geometric stability filter.',423)
bullets(451,'03    Search and false alarms',
        'Giant searches use two successive circular peaks over 0.85–10 au with a common frequency grid. The second is rescored after three harmonics and a local frequency correction. Both periods must match within 15%. For S we first fit the outer band. Inside 1 au we scan RVs when available and Gaia otherwise, requiring 2% period accuracy and half a frequency resolution element. At 1–4 au we use all available channels and 15%.',574)
bullets(596,'04    Conditional inference',
        'Two thresholds equalize blank triggers and false doubles from a balanced mixture of singles. The empirical 1% cuts use no pairs. A per-star four-state matrix maps latent occurrence to period matches. We integrate over b = P(B), p and q with flat rates or a standard normal prior on logit(p) minus logit(q). We average 256 imputed membership posteriors. The giant fits condition on published CLS ephemerides and use each arm’s own likelihood.',715)
para(747,'We approximate S membership from the RV minimum mass using isotropic inclination weights. Selection on RV detections and shared inclinations can bias this approximation. Full injected orbit refits and adaptive follow-up are outside the model.',10,14,col=muted,end=786)
end()
begin(8,'Scope and sources','What the comparison can establish',
      'The experiment measures a conditional association within existing observing schedules. The sample is selected by RV monitoring. The 100 pc forecast is a separate exercise.')
bullets(175,'Real-data checks',
    'Among 438 stars without an eligible CLS giant signal, 16, 45, 36 and 54 trigger in G, HG, GR and HGR. Unknown companions, stellar variability and residual systematics may contribute. The simulated 1% operating point does not establish 1% contamination on sky. Only matched CLS signals enter R. Future work should include blind vetting, selection by metallicity and cadence, and recovery of masses across the class boundaries.',288)
bullets(311,'Transferring sensitivity to Hipparcos',
    'HGCA EDR3 parallaxes and HYG photometry give 15,249 broad FGK candidates within 100 pc. A B–V range of 0.40 to 1.40 leaves 14,330 near the main sequence. We shrink each of 15 distance and color cells toward its shell mean. Only nine CLS schedules lie in the last shell. DR4 epoch coverage for the expanded sample remains unverified. A score test projects out the effects of b and q at the stated null rates.',421)
label(453,'RELATED WORK    /    SELECT A TITLE TO OPEN THE SOURCE')
def cite(y,head,url,note):
    link(left,y,head,url,10.2)
    para(y+18,note,9.9,13.4,col=muted,end=y+46)
cite(480,'Rosenthal et al. (2022)    •    California Legacy Survey III','https://arxiv.org/abs/2112.03399',
     'Their RV definition spans 2–30 Earth masses in minimum mass. The stellar sample, mass limits and outer-orbit cuts differ from this analysis.')
cite(544,'Lammers et al. (2026)    •    Outer giants around TESS hosts','https://arxiv.org/abs/2612.15481',
     'The DR4 study conditions on inner transiting planets and examines giants mainly at 1–4 au. Reversing the conditioning changes the numerical ratio.')
cite(608,'Liu, Hu & Zhu (2026)    •    Hot super-Earths with cold Jupiters','https://arxiv.org/abs/2612.39291',
     'The TESS search of Gaia-selected hosts uses transit radii and a shorter period range. The present RV sample cannot confirm or refute that measurement.')
ln(left,666,right,666)
label(689,'DATA, CODE AND REPRODUCTION')
base='https://github.com/phillippro/Gaia-DR4/tree/main/gold/earth-jupiter'
link(left,714,'Analysis and checks',base+'/four')
link(218,714,'Epoch data and inputs',base+'#inputs-and-provenance')
link(404,714,'Parent census',base+'/four/FGK.md')
para(740,'Gaia / ESA and DPAC, ESA Hipparcos, California Legacy Survey, Brandt (2021) HGCA and HYG v4.0 by David Nash / Astronexus. Adapted HYG counts are available under CC BY-SA 4.0. The repository includes per-star response counts and sensitivity tests.',9.8,14,col=muted,end=785)
end()
pdf.save()
