"""Regenerate the two-page student guide. Optional dependencies: ReportLab, Matplotlib."""
from pathlib import Path
import csv
import json
import matplotlib
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph

ROOT=Path(__file__).resolve().parents[1]
M=Path(matplotlib.get_data_path())/'fonts/ttf'
for face,name in [('D','DejaVuSans'),('B','DejaVuSans-Bold'),('R','DejaVuSerif'),
                  ('RB','DejaVuSerif-Bold'),('Mono','DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(face,str(M/(name+'.ttf'))))
pdfmetrics.registerFontFamily('D',normal='D',bold='B',italic='D',boldItalic='B')
W,H=612,792
L,T=46,566
A=T-L
ink='#152C3D'
muted='#445D6B'
green='#006D65'
amber='#AC451B'
blue='#4A579A'
wash='#EBF6F3'
gray='#EFF3F7'
rule='#C9D9DF'
paper='#FFFFFF'
c=canvas.Canvas(str(ROOT/'Student_guide.pdf'),pagesize=(W,H),invariant=1)
c.setTitle('HD 4113 | Guide for the student investigator')
c.setAuthor('HD 4113 research project')
r=json.loads((ROOT/'results/values.json').read_text())
with (ROOT/'results/posteriors.tsv').open() as stream:
    stats={(x['case'],x['quantity']):x for x in csv.DictReader(stream,delimiter='\t')}
tilt=stats['H','mutual']
h=r['comparison']['H']['observed']
published=r['comparison']['L']['observed']
def color(s): return HexColor(s)
def text(x,y,s,sz=10,font='D',col=ink,align='left'):
    c.setFillColor(color(col))
    c.setFont(font,sz)
    width=pdfmetrics.stringWidth(s,font,sz)
    if align=='right':x-=width
    if align=='center':x-=width/2
    assert x+width<W-24 and x>20,(s,width)
    c.drawString(x,H-y,s)
def box(x,y,w,h,col):
    c.setFillColor(color(col)); c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def line(x,y,u,v,col=rule,size=.65):
    c.setStrokeColor(color(col)); c.setLineWidth(size);c.line(x,H-y,u,H-v)
def body(x,top,txt,w=A,sz=10.1,leading=14.7,col=ink,maxh=70):
    p=Paragraph(txt,ParagraphStyle('body',fontName='D',fontSize=sz,leading=leading,
                                   textColor=color(col),spaceBefore=0,spaceAfter=0))
    _,h=p.wrap(w,maxh)
    assert h<=maxh+.01,(top,h,txt[:45])
    p.drawOn(c,x,H-top-h)
    return top+h
def header(j,title,sub):
    text(L,38,'HD 4113     /     STUDENT INVESTIGATION',9,'B',green)
    text(T,38,'24 DEC 2026     •     WORKING COPY',8.2,'B',muted,'right')
    line(L,50,T,50,green,1.15)
    text(L,84,title,23,'RB')
    body(L,99,sub,w=A,sz=10.75,leading=15.4,col=muted,maxh=47)
    line(L,752,T,752)
    text(L,769,'Working draft    /    Verify the analysis before submission',8.25,'D',muted)
    text(T,769,f'{j:02d}   /   02',8.7,'B',green,'right')
def sect(y,label):
    text(L,y,label,14,'RB')
def numbered(y,num,title,detail):
    text(L,y,f'{num:02d}',11,'B',green)
    text(L+34,y,title,11.2,'B')
    return body(L+34,y+7,detail,w=A-34,sz=10,leading=14.3,maxh=59)
def putcmd(y,cmd):
    box(L,y,A,25,gray)
    text(L+10,y+16.3,cmd,9.15,'Mono',ink)

header(1,'Which way does C move?',
       'Begin with the measured sky angle. Then ask whether the data determine the angle between the two orbits. The first question is much better constrained.')
sect(163,'One night, two calibrations')
text(T,163,'20 JUL 2016    /    PA EAST OF NORTH',8,'B',muted,'right')
q=r['comparison']['H']['predicted']['pa_deg']
cs=json.loads((ROOT/'data/classical.json').read_text())['all']['pa_deg']
def angle(row):
    value,error=row['pa_deg'],row['sigma_pa_deg']
    return value,value-error,value+error
series=[('Withheld prediction',q[2],q[1],q[3],blue),('Remeasured H2',*angle(h),green),
        ('Classical ADI',cs,None,None,ink),('Published H2',*angle(published),amber)]
xx=lambda a: 196+(a-36.)/6*290
for k in range(36,43):
    x=xx(k)
    line(x,182,x,282,rule,.55)
    text(x,296,str(k)+'°',8.3,'D',muted,'center')
for j,(label,val,lo,hi,co) in enumerate(series):
    y=194+j*25.5
    text(L,y+3.5,label,9.35,'B',co)
    text(T,y+3.5,f'{val:.2f}°',10,'B',co,'right')
    if lo is not None:
        line(xx(lo),y,xx(hi),y,co,1.7)
        for v in (lo,hi):line(xx(v),y-4,xx(v),y+4,co,1.)
    c.setFillColor(color(co));c.circle(xx(val),H-y,3.7,stroke=0,fill=1)
body(L,307,'Bars show the central 68% prediction or the reported measurement error. The classical peak has no separate error estimate. All three image reductions use the same H2 exposures.',
     sz=9.15,leading=13.2,col=muted,maxh=40)
sect(364,'Read Table 2 as four experiments')
labels=[('H','Four remeasured H2 nights','Reference direction',green),
        ('L','Two published positions','Changes epochs and reduction',amber),
        ('W','All SPHERE positions withheld','Tests the early images',blue),
        ('S','Only 2016 PA set to 41.3°','Artificial perturbation of H',muted)]
box(L,378,A,23,ink)
for x,s in [(L+9,'FIT'),(L+46,'SPHERE INPUT'),(L+274,'INCLINATION'),(L+370,'PURPOSE')]:
    text(x,393,s,7.9,'B',paper)
for j,(k,name,purpose,col) in enumerate(labels):
    y=401+j*26
    if j%2==0:box(L,y,A,26,gray)
    text(L+10,y+17,k,10,'B',col)
    text(L+46,y+17,name,9.1,'D',ink)
    text(L+275,y+17,f'{float(stats[k,"i_C"]["p50"]):.2f}°',9.7,'B',col)
    text(L+370,y+17,purpose,8.65,'D',ink)
line(L,505,T,505)
body(L,516,'Inclinations below 90° correspond to increasing position angle. All four fits use the same 459 RVs, 679 Gaia CCDs, 97 calibrated Hipparcos scans and two GRAVITY positions.',
     sz=9.45,leading=13.35,col=muted,maxh=41)
box(L,565,A,79,wash)
text(L+13,585,'The distinction to defend',10.4,'B',green)
body(L+13,593,f'Changing only the 2016 PA moves C toward edge-on. Replacing the four nights with the published pair reverses the direction. In fit H the mutual tilt has a 95% interval of {float(tilt["p025"]):.1f}°–{float(tilt["p975"]):.1f}°. A retrograde configuration remains uncertain.',w=A-26,sz=9.6,leading=13.35,maxh=43)
sect(676,'Your first meeting')
body(L,688,'Read Figures 1–3. Run the notebook in guide/Investigate.ipynb or follow the student README. Bring one plot, one possible systematic and one sentence in the abstract that you would keep, qualify or remove. Explain what evidence drove that decision.',sz=10,leading=14.5,maxh=49)
c.showPage()

header(2,'Three tests for the next draft',
       'Keep a dated record in guide/Research_plan.md. State how you will interpret each outcome before looking at the result, including a failed detection or a disagreement.')
numbered(165,1,'Recover north independently',
         'Use the notebook to reconstruct both 2016 angles. Then trace a positive east offset through the detector transformation. Reverse the true-north sign in a copy and compare the predicted 3.58° shift with the observed 3.39° difference.')
body(L+34,226,'<b>Next observation to reduce.</b> The contemporaneous IFS YJ channel was reported at 41.1° ± 0.4°. The 22 records in guide/ifs_2016.tsv identify the sequence. Retrieve the spectra and calibration files from ESO. Check both parity and orientation without using C as a reference.',w=A-34,sz=9.9,leading=14.1,col=muted,maxh=60)
line(L,297,T,297)
numbered(321,2,'Test the planet’s pole against Gaia noise',
         'From hd4113/calibration, follow the setup in the student README. Refit H with the shared Gaia noise fixed at 30 and 60 microarcseconds. Check convergence and report both inclinations, the node difference and the mutual angle.')
putcmd(385,'python3 coralie/published.py --imaging H --transit-uas 30 --sample')
body(L+34,420,'<b>Decision.</b> If the mutual angle shifts and the outer inclination holds, revise the claim about the planet. Preserve the separate conclusion about C. A short run is only a code check.',w=A-34,sz=9.9,leading=14.1,col=muted,maxh=47)
line(L,471,T,471)
numbered(495,3,'Freeze the forecast before using a new position',
         'For 15 August 2027 at 07:50 UT, the median predictions differ by 8.2 mas. After fitting H, L and W, run the forecast from hd4113/student with the actual epoch in JD TDB.')
box(L,542,A,56,wash)
for i,(k,label) in enumerate([("H","H   /   REMEASURED"),("L","L   /   PUBLISHED")]):
    x=L+13+260*i
    f=r["fits"][k]["forecast"]
    text(x,560,label,8.4,'B',green if i==0 else amber)
    text(x,584,f'E  +{f["east_mas"][2]:.1f}     N  +{f["north_mas"][2]:.1f}  mas',12.1,'B')
line(L+258,552,L+258,588,'#b9d8cf')
putcmd(608,'python3 analysis/forecast.py --jd 2461632.8271896173')
body(L+34,645,'<b>Decision.</b> Compare the new east and north offsets with both full predictions. If both fit poorly, examine shared calibration errors and revisit the model. The paper’s 2 mas example assumes independent Gaussian errors per coordinate.',w=A-34,sz=9.9,leading=14.1,col=muted,maxh=48)
line(L,700,T,700)
body(L,711,'Before submission, verify the references and plots, agree on authorship and data rights, and revise the AI disclosure with the investigators. Preserve any null result in the next draft.',sz=9.2,leading=13,col=muted,maxh=35)
c.showPage()
c.save()
