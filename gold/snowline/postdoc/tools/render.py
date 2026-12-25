"""Render Research_plan.md, the three figures and a bookmarked PDF.

Requires Python 3.9+, ReportLab, the DejaVu fonts distributed by matplotlib,
and PyMuPDF for standalone PNGs. The handoff already
includes rendered copies. This is a small renderer for this document's Markdown.
"""
import argparse
import csv
import html
import math
import re
import tempfile
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT, TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph
from prepare import ROOT, CHECK, AUX, RV, GROUPS, read, require

W, H = A4
LEFT = 45.5
WIDTH = W - 2*LEFT
TOP = H - 61
BOTTOM = 59
INK = '#142F42'
TEXT = '#203747'
SOFT = '#475F6F'
BLUE = '#006862'
ORANGE = '#AE4B1D'
PALE = '#E9F4F1'
LIGHT = '#F2F6F8'
LINE = '#CDDCDF'
LIGHTGREY = '#6A818F'
WHITE = '#FFFFFF'
TABLE_WIDTHS = {
    2:[.215,.23,.245,.31],
    4:[[.168,.13,.155,.205,.171,.171],[.365,.15,.17,.17,.145]],
    5:[.244,.115,.112,.13,.207,.192],
    6:[.184,.18,.636],
    9:[.265,.735],
    11:[.31,.69],
    13:[.165,.216,.268,.351],
    14:[.175,.45,.375],
}
SECTIONS = {'windows':151,'periods':162,'power':148}


def setup(fonts=None):
    if fonts is None:
        from matplotlib import get_data_path
        fonts = Path(get_data_path())/'fonts'/'ttf'
    for key, stem in [('Book','DejaVuSerif'),('Sans','DejaVuSans')]:
        for tag, suffix in [('', ''),('B','-Bold'),('I','-Italic' if key=='Book' else '-Oblique'),
                            ('BI','-BoldItalic' if key=='Book' else '-BoldOblique')]:
            name = key+tag
            pdfmetrics.registerFont(TTFont(name,str(fonts/(stem + suffix + '.ttf'))))
        pdfmetrics.registerFontFamily(key,normal=key,bold=key+'B',italic=key+'I',boldItalic=key+'BI')
    pdfmetrics.registerFont(TTFont('Mono',str(fonts/'DejaVuSansMono.ttf')))


def color(code):
    return colors.HexColor(code)


def line(c,x,y,u,v,ink=LINE,weight=.65):
    c.setStrokeColor(color(ink))
    c.setLineWidth(weight)
    c.line(x,y,u,v)


def box(c,x,y,w,h,ink=LIGHT):
    c.setFillColor(color(ink))
    c.rect(x,y,w,h,stroke=0,fill=1)


def label(c,x,y,s,sz=9,face='Sans',ink=INK,anchor='left',limit=None):
    c.setFillColor(color(ink))
    c.setFont(face,sz)
    if limit:
        require(pdfmetrics.stringWidth(s, face, sz) <= limit, 'label overflow '+s)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[anchor](x,y,s)


def dot(c,x,y,r,col):
    c.setFillColor(color(col))
    c.circle(x,y,r,stroke=0,fill=1)


def diamond(c,x,y,r,col):
    c.saveState()
    c.translate(x,y)
    c.rotate(45)
    box(c,-r/2,-r/2,r,r,col)
    c.restoreState()


def window_chart(c):
    rows = {v['scale']: v for v in read(CHECK/'windows.tsv') if v['group']=='all'}
    labels = [('fixed_1400d','1,400 days'),('nominal','Nominal line'),
              ('outer_midpoint','Just outside'),('10au','10 au'),('20au','20 au')]
    x0,x1 = 106,390
    head=135
    label(c,0,head,'One full period covered',9.6,'SansB')
    label(c,WIDTH-47,head,'RV',9.1,'SansB',BLUE,'right')
    label(c,WIDTH,head,'Gaia',9.1,'SansB',ORANGE,'right')
    label(c,x1,head,'490 stars',8.8,'Sans',SOFT,'right')
    line(c,0,head-6,WIDTH,head-6)
    for j,(key,txt) in enumerate(labels):
        r = rows[key]
        y = 113 - 23.6*j
        label(c,0,y-3.6,txt,9.4,'SansB' if j==2 else 'Sans',INK)
        for i,(k,col) in enumerate((('rv_span_ok',BLUE),('gaia_span_ok',ORANGE))):
            yy = y+1.7-i*6.5
            a = int(r[k])
            box(c,x0,yy,x1-x0,4.5,'#E8EFF1')
            if a:
                box(c,x0,yy,(x1-x0)*a/int(r['n']),4.5,col)
            label(c,WIDTH-47+i*47,y-3.6,str(a),10,'SansB',col,'right')
    line(c,0,4,WIDTH,4)


def period_chart(c):
    rows = {v['group']:v for v in read(AUX/'volume_census.tsv') if v['case']=='primary'}
    x0,x1 = 126,WIDTH-13
    def pos(d):
        return x0+(x1-x0)*(d-950)/1050
    dot(c,4,150,3.4,BLUE)
    label(c,13,147,'Observed mode and 95% interval',8.9,'SansB',BLUE)
    diamond(c,222,150,6.8,ORANGE)
    label(c,232,147,'Nominal before selection',8.9,'SansB',ORANGE)
    c.setDash(3,2)
    line(c,399,150,416,150,LIGHTGREY,1.1)
    c.setDash()
    label(c,423,147,'1,400 days',8.9,'Sans',SOFT)
    for tick in range(1000,2001,200):
        x = pos(tick)
        if tick==1400: c.setDash(3,2)
        line(c,x,33,x,132,LIGHTGREY if tick==1400 else LINE,1.0 if tick==1400 else .5)
        c.setDash()
        label(c,x,20,format(tick,','),8.7,'Sans',SOFT,'center')
    label(c,0,20,'Stellar mass (solar)',8.5,'Sans',SOFT)
    label(c,(x0+x1)/2,4,'Orbital period (days)',9,'SansB',INK,'center')
    line(c,x0,33,x1,33)
    for j,(g,txt) in enumerate(zip(GROUPS,['0.6 to below 0.8','0.8 to below 1.0','1.0 through 1.4'])):
        r = rows[g]
        y = 116-j*33
        label(c,0,y-3,txt,9.0,'SansB',INK)
        vals = [pos(float(r[k])) for k in ('mode_lo','mode','mode_hi','nominal')]
        l,m,h,n = vals
        line(c,l,y,h,y,BLUE,1.55)
        for a in (l,h):
            line(c,a,y-3.5,a,y+3.5,BLUE,1.0)
        dot(c,m,y,3.7,BLUE)
        # Separate the two symbols where their x coordinates are close.
        diamond(c,n,y-7 if abs(n-m)<13 else y,6.8,ORANGE)


def planning():
    rows = {r['zone']:int(r['selected'])/int(r['trials']) for r in read(RV/'results/rv_recovery.tsv')
            if r['group']=='all' and r['lo']=='0.3' and r['hi']=='20'}
    a,b,c = [rows[k] for k in ('inside','line','outside')]
    p0 = b / (a+b+c)
    peak = math.sqrt(math.pi/2)*math.erf(1/math.sqrt(2))
    wing = math.sqrt(math.pi/2)*(math.erf(3/math.sqrt(2))-math.erf(1/math.sqrt(2))) / 2
    p1 = b*(1+peak) / (b*(1+peak)+(a+c)*(1+wing))
    points=[]
    for n in range(1,241):
        def pmf(k,p):
            return math.comb(n,k)*p**k*(1-p)**(n-k)
        prob, power = 0.0,0.0
        for k in range(n,-1,-1):
            prob += pmf(k,p0)
            if prob > .05:
                break
            power += pmf(k,p1)
        points.append((n,power,k+1))
    require(points[33][2] == 17 and round(points[33][1],6) == .302636 and
            round(points[199][1],6) == .895907, 'power')
    return points


def power_chart(c):
    data=planning()
    x0,x1,y0,y1 = 43,WIDTH-15,32,136
    def x(n):
        return x0+(x1-x0)*n/240
    def y(p):
        return y0+(y1-y0)*p
    for n in (0,40,80,120,160,200,240):
        label(c,x(n),19,str(n),8.6,'Sans',SOFT,'center')
    label(c,(x0+x1)/2,3,'Independent companions across all three bands',9.1,'SansB',INK,'center')
    for p in (0,.2,.4,.6,.8,1):
        if p==.8:c.setDash(4,2)
        line(c,x0,y(p),x1,y(p),ORANGE if p==.8 else LINE,.95 if p==.8 else .5)
        c.setDash()
        label(c,x0-7,y(p)-3,f'{100*p:.0f}%',8.6,'SansB' if p==.8 else 'Sans',ORANGE if p==.8 else SOFT,'right')
    c.setStrokeColor(color(BLUE))
    c.setLineWidth(.9)
    path=c.beginPath()
    for n,p,_ in data:
        (path.moveTo if n==1 else path.lineTo)(x(n),y(p))
    c.drawPath(path,fill=0,stroke=1)
    for n in (34,200):
        p=data[n-1][1]
        dot(c,x(n),y(p),3,ORANGE)
        if n==34:
            line(c,x(n),y(p)+4,x(n),y(p)+17,ORANGE,.7)
            label(c,x(n),y(p)+20,'34 orbits, 30%',8.5,'SansB',ORANGE,'center')
        else:
            line(c,x(n),y(p)-4,x(n),y(.65)+4,ORANGE,.7)
            label(c,x(n),y(.65)-6,'200 orbits, 90%',8.5,'SansB',ORANGE,'center')
    label(c,x0+3,y1-11,'Probability of detecting a twofold peak',8.7,'SansB',INK)


def chart(c,name):
    {'power':power_chart,'periods':period_chart,'windows':window_chart}[name](c)


def export_images():
    import fitz
    directory=ROOT/'figures'
    directory.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        for name,h in SECTIONS.items():
            f=Path(tmp)/(name+'.pdf')
            c=Canvas(str(f),pagesize=(WIDTH+6,h+6),invariant=True)
            c.translate(3,3)
            chart(c,name)
            c.showPage()
            c.save()
            with fitz.open(f) as pdf:
                factor=1650/pdf[0].rect.width
                pdf[0].get_pixmap(matrix=fitz.Matrix(factor,factor),alpha=False).save(str(directory/(name+'.png')))


def inline(s):
    s=html.escape(s,quote=False)
    s=re.sub(r'\[(.+?)\]\((https?://[^\s\)]+)\)',r'<link href="\2" color="'+BLUE+r'"><u>\1</u></link>',s)
    s=re.sub(r'`([^`]+)`',r'<font name="Mono" size="8.7">\1</font>',s)
    s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'M\^α',r'M<super>α</super>',s)
    return s.replace('\n','<br/>')


def parse(txt):
    pages=[]
    for p in txt.split('<!-- page | ')[1:]:
        section,content=p.split(' -->',1)
        blocks=[]
        for part in content.strip().split('\n\n'):
            raw=part.strip()
            if not raw:
                continue
            if raw.startswith('# '):
                blocks.append(('title',raw[2:]))
            elif raw.startswith('## '):
                blocks.append(('h2',raw[3:]))
            elif raw.startswith('|'):
                rows=[[v.strip() for v in t.strip('|').split('|')] for t in raw.splitlines()]
                blocks.append(('table',rows))
            elif raw.startswith('!['):
                blocks.append(('figure',raw.split('(figures/')[1].split('.')[0]))
            elif raw.startswith('```'):
                blocks.append(('code',raw.splitlines()[1:-1]))
            elif raw.startswith('> '):
                blocks.append(('quote',raw[2:]))
            elif raw.startswith('*') and not raw.startswith('**') and raw.endswith('*'):
                blocks.append(('caption',raw[1:-1]))
            elif raw.startswith('1. '):
                for row in raw.splitlines():
                    blocks.append(('number',row))
            elif raw.startswith('**') and raw.endswith('**'):
                blocks.append(('eq',raw[2:-2]))
            else:
                blocks.append(('para',raw))
        pages.append((section,blocks))
    return pages


def paragraph(s,face,sz,lead,ink,width,align=TA_LEFT):
    sty=ParagraphStyle('s', fontName=face, fontSize=sz, leading=lead, textColor=color(ink),
                       alignment=align, splitLongWords=1, spaceBefore=0,spaceAfter=0,allowWidows=1)
    p=Paragraph(inline(s),sty)
    _,h=p.wrap(width,2000)
    return p,h


def draw_page(c,num,section,blocks,total,scale=1.0):
    y=TOP
    table_idx=0
    size = 10.65*scale
    lead = size*1.396
    small=9.2*scale
    gap=8.15*scale
    if c:
        c.bookmarkPage('p'+str(num))
        c.addOutlineEntry(blocks[0][1], 'p'+str(num),0,False)
        label(c,LEFT,H-34,'GAIA DR4     /     SNOW LINE',9,'SansB',BLUE)
        label(c,W-LEFT,H-34,section.upper(),8.3,'SansB',SOFT,'right')
        line(c,LEFT,H-43,W-LEFT,H-43)
        line(c,LEFT,44,W-LEFT,44)
        label(c,LEFT,28,'Joint RV and astrometric survey     /     Research plan     /     24 December 2026',8,'Sans',SOFT)
        label(c,W-LEFT,28,f'{num:02}   /   {total:02}',8.4,'SansB',INK,'right')
    for n,(kind,s) in enumerate(blocks):
        if kind=='table':
            widths=TABLE_WIDTHS[num]
            if isinstance(widths[0],list): widths=widths[table_idx]
            table_idx+=1
            require(len(widths)==len(s[0]) and abs(sum(widths)-1)<1e-5,'table width')
            align=[TA_RIGHT if v.endswith(':') else TA_LEFT for v in s[1]]
            cols=[v*WIDTH for v in widths]
            for j,row in enumerate([s[0]]+s[2:]):
                px=6.2*scale
                py=(5.7 if num in (6,9,11,14) else 4.65)*scale
                require(len(row)==len(widths), 'format of row '+row[0])
                cells=[]
                for i,item in enumerate(row):
                    sz=(8.45 if not j else (9.17 if num==14 else 9.35))*scale
                    face='SansB' if not j or (i==0 and num in (6,9,11,14)) or row[0] in ('Total','Combined') else 'Sans'
                    cells.append(paragraph(item,face,sz,sz*1.33,WHITE if not j else TEXT,
                                            cols[i]-2*px,align[i]))
                rowh=max(h for p,h in cells)+2*py
                if c:
                    box(c,LEFT,y-rowh,WIDTH,rowh,
                        INK if not j else (PALE if row[0] in ('Total','Combined') else (LIGHT if j%2==0 else WHITE)))
                    x=LEFT
                    for i,(p,h) in enumerate(cells):
                        p.drawOn(c,x+px,y-h-py)
                        x+=cols[i]
                    if j:
                        line(c,LEFT,y-rowh,W-LEFT,y-rowh,LINE,.42)
                y-=rowh
            y-=gap
        elif kind=='figure':
            fh=SECTIONS[s]
            y-=fh
            if c:
                c.saveState()
                c.translate(LEFT,y)
                chart(c,s)
                c.restoreState()
            y-=gap*.7
        elif kind=='code':
            fh=(15+12.4*len(s))*scale
            if c:
                box(c,LEFT,y-fh,WIDTH,fh,LIGHT)
                for j,t in enumerate(s):
                    label(c,LEFT+11,y-(16.15+12.4*j)*scale,t,9.1*scale,'Mono',INK,limit=WIDTH-22)
            y-=fh+gap
        elif kind=='quote':
            px=13*scale
            p,h=paragraph(s,'Sans',10.1*scale,14.2*scale,INK,WIDTH-2*px)
            fh=h+19*scale
            if c:
                box(c,LEFT,y-fh,WIDTH,fh,PALE)
                box(c,LEFT,y-fh,2.3,fh,BLUE)
                p.drawOn(c,LEFT+px,y-h-9*scale)
            y-=fh+gap
        else:
            face,sz,leading,ink,align,offset='Book',size,lead,TEXT,TA_LEFT,0
            bottom=gap
            if kind=='title':
                if num==1:
                    s='Do giant companions pile up<br/>at the water snow line?'.replace('<br/>','\n')
                face,sz,ink='SansB',(28.0 if num==1 else 21.5),INK
                if num!=1:sz=min(sz,WIDTH/pdfmetrics.stringWidth(s,'SansB',1))
                leading=sz*1.19
                bottom=11.5
            elif kind=='h2':
                y-=4.4*scale
                face,sz,leading,ink,bottom='SansB',13.2*scale,16.8*scale,BLUE,6.6*scale
            elif kind=='caption':
                face,sz,leading,ink='Sans',small,small*1.36,SOFT
                bottom=gap*1.15
            elif kind=='eq':
                face,sz,leading,ink,align='SansB',10.45*scale,14.4*scale,BLUE,TA_CENTER
            elif kind=='number':
                offset=21
                if c:label(c,LEFT,y-size,s[0],size,'SansB',BLUE)
                s=s[3:]
                bottom=gap*.78
            elif num==1 and n==1:
                face,sz,leading,ink='Sans',10.3*scale,15*scale,SOFT
                bottom=gap*1.45
            p,h=paragraph(s,face,sz,leading,ink,WIDTH-offset,align)
            if c:
                p.drawOn(c,LEFT+offset,y-h)
            y-=h+bottom
    return y+gap


def make_pdf(out):
    raw=(ROOT/'Research_plan.md').read_text(encoding='utf-8')
    pages=parse(raw)
    require(len(pages)==15,'page count')
    for font in ('Book','BookB','Sans','SansB'):
        missing = [ch for ch in set(raw) if not ch.isspace() and
                   ord(ch) not in pdfmetrics.getFont(font).face.charWidths]
        require(not missing, f'missing glyphs {font} {missing}')
    out.parent.mkdir(exist_ok=True,parents=True)
    c=Canvas(str(out),pagesize=A4,invariant=True,pageCompression=1)
    c.setDateFormatter(lambda *args: 'D:20261224000000Z')
    c.setTitle('Do giant companions pile up at the water snow line?')
    c.setSubject('Postdoctoral research plan for a joint radial velocity and astrometric survey')
    c.setAuthor('Gaia DR4 snow-line project')
    c.setCreator('Snow-line research plan')
    for num,(section,blocks) in enumerate(pages,1):
        sc=1.02
        while sc>.83 and draw_page(None,num,section,blocks,len(pages),sc)<BOTTOM:
            sc=round(sc-.005,3)
        end=draw_page(c,num,section,blocks,len(pages),sc)
        print(f'Page {num:02}  body {10.65*sc:.2f} pt   ends {end:.1f}   {section}')
        require(end>=BOTTOM-.1,'overflow page '+str(num))
        c.showPage()
    c.save()


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fonts',type=Path, help='folder with DejaVu TTF fonts instead of matplotlib defaults')
    ap.add_argument('--out',type=Path,default=ROOT/'output/pdf/Snowline_research_plan.pdf')
    ap.add_argument('--figures',action='store_true', help='also refresh PNGs referenced in Markdown')
    args=ap.parse_args()
    setup(args.fonts)
    make_pdf(args.out)
    if args.figures: export_images()
