"""Render the two-page research note from the audited 23 December snapshot."""
import json
from pathlib import Path

import fitz
import pandas as pd
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
DATA = HERE / 'results'
OUT = HERE / 'output' / 'pdf'
W, H = A4
L, R = 43, W-43
INK, MUTED = '#162F43', '#486274'
TEAL, AMBER = '#00756E', '#AD471E'
LINE, TINT = '#D2DFE4', '#EFF5F6'
REG, BOLD = 'Helvetica', 'Helvetica-Bold'


def text(x,y,content,size=10,font=REG,color=INK,align='left'):
    c.setFont(font, size)
    c.setFillColor(HexColor(color))
    fn = dict(left=c.drawString, center=c.drawCentredString, right=c.drawRightString)[align]
    fn(x,H-y,str(content))


def paragraph(y,content,size=10.7,leading=15,color=INK):
    for line in simpleSplit(content,REG,size,R-L):
        text(L,y,line,size,REG,color)
        y += leading
    return y


def rule(y,x=L,end=R,color=LINE):
    c.setLineWidth(.7)
    c.setStrokeColor(HexColor(color))
    c.line(x,H-y,end,H-y)


def header(page,label,title):
    text(L,40,'HAT-P-7     /     '+label,9.4,BOLD,TEAL)
    text(R,40,'RESEARCH NOTE      23 DEC 2026',9,REG,MUTED,'right')
    rule(51)
    text(L,88,title,25,'Times-Bold')
    rule(794)
    text(L,811,'Gaia-DR4   /   hat-p-7   /   recheck',9,REG,MUTED)
    text(R,811,f'{page}   /   2',9,BOLD,MUTED,'right')


def table(y,headers,rows,coords):
    for n,row in enumerate([headers]+rows):
        for i,(x,s) in enumerate(zip(coords,row)):
            text(x,y,s,9.1 if not n else 10.2,BOLD if not n else REG,
                 TEAL if not n else INK,'right' if i else 'left')
        rule(y+7)
        y+=23


def imaging():
    header(1,'KECK IMAGING','The 2014 peak depends on calibration')
    d = pd.read_csv(DATA / 'imaging.tsv', sep='\t')
    info = json.loads((DATA / 'imaging.json').read_text())
    pilot = d[d.method=='pilot'].set_index('object')
    weighted = d[d.method=='shrink_0.65'].set_index('object')
    paragraph(116,'The Keck NIRC2 data show a weak peak at 84 milliarcseconds (mas) and position angle 238°. '
              'Five of six reference stars have stronger peaks in the same search. The data do not establish a '
              'detection of the intermediate companion c.',11.5,16)
    text(L,191,'Peak fitted flux ratio in the same search region',13.2,BOLD)
    text(L,209,'K\u2032 nine-hole mask, 13 August 2014 UT     /     50-100 mas, 230-270°',9.5,REG,MUTED)
    x0 = L+99
    width = (R-x0)/3.6
    for x in range(4):
        c.setStrokeColor(HexColor(LINE))
        c.setLineWidth(.55)
        c.line(x0+x*width,H-232,x0+x*width,H-401)
        text(x0+x*width,416,f'{x}%',9,REG,MUTED,'center')
    for i,key in enumerate(pilot.index):
        y = 244+24*i
        text(L,y+3,'HAT-P-7' if not i else key,10,BOLD if not i else REG)
        a,b = [x0+width*frame.loc[key,'peak_pct'] for frame in [pilot,weighted]]
        rule(y,min(a,b),max(a,b),'#91ACB6')
        c.setFillColor(HexColor(TEAL))
        c.circle(a,H-y,4,fill=1,stroke=0)
        c.setFillColor(HexColor(AMBER))
        c.rect(b-3.2,H-y-3.2,6.4,6.4,fill=1,stroke=0)
    c.setFillColor(HexColor(TEAL))
    c.circle(L+4,H-438,4,fill=1,stroke=0)
    text(L+14,441,'Original pilot',9.5,BOLD,TEAL)
    c.setFillColor(HexColor(AMBER))
    c.rect(L+113,H-441.2,6.4,6.4,fill=1,stroke=0)
    text(L+128,441,'Covariance weighting with 65% shrinkage',9.5,BOLD,AMBER)
    text(L,473,'Sensitivity of the target fit',13.2,BOLD)
    rows=[]
    for name,label in [('pilot','Original pilot'),('shrink_0.25','25% shrinkage'),
                       ('shrink_0.65','65% shrinkage'),('shrink_1.00','100% shrinkage')]:
        g = d[d.method==name].set_index('object')
        t = g.loc['KOI-0002']
        n = (g.drop('KOI-0002').peak_pct>=t.peak_pct).sum()
        rows.append([label,f'{t.peak_mas:.0f} mas, {t.peak_deg:.0f}°',f'{t.peak_pct:.3f}%',
                     f'{t.old_peak_pct:.3f}%',f'{n} / 6'])
    table(496,['Model','Peak location','Peak','At 84 mas, 238°','Controls as high'],rows,
          [L,248,318,435,R])
    paragraph(621,'The original search used the median reference phase. Projecting 84 closure phases onto 28 '
              'independent coordinates and shrinking the covariance shifts the peak to the search boundary '
              'in two fits. Each control was held out of its own calibration. These six controls cannot provide '
              'a reliable false-alarm probability.')
    text(L,698,'What the archive supports',12,BOLD)
    paragraph(718,f'The replay matched all 1,066 grid rows, 12 predicted epochs and eight adaptive-optics stacks '
              f'({info["ao_frames"]} frames). The mask fit used eight target frames and 47 of 111 reference frames. '
              'It starts from the pilot closure phases. The raw FITS reduction and the 2012 mask data remain unchecked.',
              10,13.5,MUTED)
    text(L,779,'Source    Keck Observatory Archive / WMKO, HAT-P-7c_analysis pilot, 19 December 2026.',8.8,REG,MUTED)
    c.showPage()


def dynamics():
    header(2,'PAIRED SIMULATIONS','The wide star lowers the pericentre of c')
    df = pd.read_csv(DATA / 'branches.tsv', sep='\t')
    stats = pd.read_csv(DATA / 'tests.tsv', sep='\t')
    shared = stats[stats.window=='shared']
    cross = shared[shared.endpoint=='cross10'].iloc[0]
    excite = shared[shared.endpoint=='excite40'].iloc[0]
    cases = pd.read_csv(DATA / 'boundary.tsv', sep='\t')
    revisit = cases[(cases.step=='quarter') & (cases.changed_route==1)]
    paragraph(116,f'With the distant star B, the pericentre of c fell below 10 au in {cross.withB} of {cross.pairs} eligible '
              f'phases, versus {cross.without} without B. All crossings came from {cross.positive} orbital draws. '
              'These simulations omit tides and cannot determine whether planet b migrated.',11.5,16)
    text(L,190,'Events per orbital draw',13.2,BOLD)
    text(L,208,'Each cell counts phases out of four. A dash marks a draw outside the initial pericentre cut.',9.5,REG,MUTED)
    ids = sorted(df.loc[df.q0>=8,'id'].unique())
    dx = (R-L-111)/len(ids)
    palette = [TINT,'#C5DFDC','#85BEB6','#398F87',TEAL]
    for i,k in enumerate(ids):
        text(L+111+(i+.5)*dx,231,k,8.8,REG,MUTED,'center')
    for j,(event,title) in enumerate([('cross10','Pericentre < 10 au'),('excite40','Planet b, e > 0.4')]):
        y = 253 + j*99
        for n,(step,b) in enumerate([('main',0),('main',1),('half',0),('half',1)]):
            yy = y+18*n
            text(L,yy+3,('0.125' if step=='main' else '0.0625')+' yr',8.6,REG,MUTED)
            text(L+53,yy+3,'With B' if b else 'No B',8.8,BOLD if b else REG)
            a = df[(df.step==step)&(df.B==b)].groupby('id')['shared_'+event].sum(min_count=4)
            for i,k in enumerate(ids):
                x = L+111+i*dx
                val = a.loc[k]
                if pd.isna(val):
                    text(x+dx*.5,yy+3,'-',9,REG,MUTED,'center')
                    continue
                c.setFillColor(HexColor(palette[int(val)]))
                c.rect(x+.7,H-yy-8,dx-1.4,16,fill=1,stroke=0)
                text(x+dx*.5,yy+3,int(val),8.9,BOLD,'#FFFFFF' if val>=3 else INK,'center')
        if j==0:
            text(L,232,title,10,BOLD,TEAL)
        else:
            text(L,332,title,10,BOLD,TEAL)
    rows=[]
    for r in shared.itertuples():
        rows.append(['Pericentre < 10 au' if r.endpoint=='cross10' else 'Planet b, e > 0.4',
                     '0.125' if r.step=='main' else '0.0625',f'{r.without}/{r.pairs}',f'{r.withB}/{r.pairs}',
                     f'{r.delta:+.1f}  [{r.lo:+.1f}, {r.hi:+.1f}]',f'{r.p:.4f}'])
    table(443,['Endpoint','Step (yr)','No B','With B','Difference and 95% CI (pp)','P'],rows,
          [L,194,249,307,496,R])
    paragraph(565,'Each phase ends at the last checkpoint shared by both branches and steps. We require initial '
              'pericentre above 10 au for the crossing test and at least 8 au for the eccentricity test. Intervals '
              'resample draws. Two-sided sign flips keep four phases together. Both tests are exploratory.',
              10.1,14,MUTED)
    text(L,642,'What changed from the archived experiment',12,BOLD)
    paragraph(662,'The original non-KPF draws were unavailable. We sampled 24 orbits from the exploratory KPF '
              'posterior. Planet b started on a circular 3 au orbit. B had 0.15 solar masses, a semimajor axis '
              'of 730 au and eccentricity 0.7.',10.3,14)
    counts = df.groupby(['step','trigger']).size().unstack(fill_value=0)
    paragraph(714,f'Halving the step changed {excite.changed_branches} of {excite.compared_branches} eccentricity flags. '
              f'Only {counts.loc["main","end"]} and {counts.loc["half","end"]} trajectories reached 1 Myr. '
              'Forty needed direct integration from the start. The rest stopped early. At 0.03125 yr, '
              f'{sum(revisit.trigger=="switch")} of the {len(revisit)} cases that changed stopping decisions '
              'again stopped early. Individual trajectories remain sensitive to step size.',10.3,14)
    text(L,779,'Source    KPF pilot posterior and REBOUND 4.6.0 WHFast. See initial.tsv, branches.tsv and tests.tsv.',8.8,REG,MUTED)
    c.showPage()


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True, parents=True)
    c = Canvas(str(OUT/'HAT-P-7_recheck.pdf'), pagesize=A4, invariant=1)
    c.setTitle('HAT-P-7 | Imaging and paired orbital checks')
    c.setAuthor('Gaia-DR4 research project')
    imaging()
    dynamics()
    c.save()
    with fitz.open(OUT/'HAT-P-7_recheck.pdf') as doc:
        doc[1].get_pixmap(matrix=fitz.Matrix(3,3), clip=fitz.Rect(25,163,W-25,548)).save(
            DATA/'comparison.png')
