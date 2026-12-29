"""Three-page research note. Run figures.py and diagnostics.py before this."""
from statistics import median
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.utils import ImageReader
from matplotlib import get_data_path
from catalog import read,OUT

TARGET=OUT/'pdf'/'SN2015da_power_sources.pdf'
BASE='https://github.com/phillippro/Gaia-DR4/tree/main/supernovae/paper/'
W,H=612,792
L,R=43,569
fonts=Path(get_data_path())/'fonts'/'ttf'
for alias,name in [('Body','DejaVuSans'),('Bold','DejaVuSans-Bold'),('Lead','DejaVuSerif-Bold')]:
    pdfmetrics.registerFont(TTFont(alias,str(fonts/(name+'.ttf'))))

INK='#132B41'
MUTED='#465F71'
TEAL='#006C67'
RULE='#C4D1D8'
FAINT='#EAF5F2'
COPPER='#A64B1B'
def ink(s):return colors.HexColor(s)
def text(x,y,t,size=10.3,font='Body',color=INK,align='left'):
    width=pdfmetrics.stringWidth(t,font,size)
    a=x if align=='left' else x-width
    if a<27 or a+width>W-27:raise ValueError((t,a,width))
    page.setFillColor(ink(color));page.setFont(font,size)
    page.drawString(a,H-y,t)
def rule(y,color=RULE,width=.65):
    page.setStrokeColor(ink(color));page.setLineWidth(width)
    page.line(L,H-y,R,H-y)
def para(y,s,size=10.25,leading=14,color=INK,font='Body',end=None):
    words=s.split()
    line=''
    for w in words:
        z=(line+' '+w).strip()
        if pdfmetrics.stringWidth(z,font,size)>R-L:
            text(L,y,line,size,font,color);y+=leading
            line=w
        else:
            line=z
    if line:text(L,y,line,size,font,color)
    if end is not None and y>end:raise ValueError((y,end,line))
    return y
def heading(y,s):text(L,y,s,12.0,'Bold')
def top(number,section,title):
    text(L,35,'SN 2015da    /    RESEARCH NOTE',9.2,'Bold',TEAL)
    text(R,35,section,9.2,'Bold',MUTED,'right')
    rule(45,TEAL,1.25)
    text(L,79,title,21.8,'Lead')
    rule(751)
    text(L,769,'Discussion material    ·    29 December 2026',8.5,'Body',MUTED)
    text(R,769,str(number)+'   /   3',8.6,'Bold',TEAL,'right')
def plot(name,y):
    path=OUT/'figures'/(name+'.png')
    im=ImageReader(str(path));w,h=im.getSize()
    size=(R-L)*h/w
    page.drawImage(im,L,H-y-size,width=R-L,height=size)
    return y+size
def table(y,x,header,rows,mark=(),h=16.5):
    widths=[x[j+1]-a if j<len(x)-1 else 0 for j,a in enumerate(x)]
    for j,t in enumerate(header):
        text(x[j],y,t,8.7,'Bold',MUTED,'right' if j else 'left')
    rule(y+5)
    for i,r in enumerate(rows):
        top=y+5+i*h
        if i in mark:
            page.setFillColor(ink(FAINT))
            page.rect(L,H-top-h,R-L,h,fill=1,stroke=0)
        prev=L-10
        for j,t in enumerate(r):
            font='Bold' if i in mark else 'Body'
            col=TEAL if i in mark else INK
            size=9.15
            width=pdfmetrics.stringWidth(t,font,size)
            left=x[j]-width if j else x[j]
            if left<prev+4:raise ValueError((r,prev,left))
            text(x[j],top+h*.72,t,size,font,col,'right' if j else 'left')
            prev=left+width
    rule(y+5+h*len(rows))
    return y+5+h*len(rows)

def link(x,y,s,url):
    text(x,y,s,9.2,'Bold',TEAL)
    width=pdfmetrics.stringWidth(s,'Bold',9.2)
    page.linkURL(url,(x,H-y-3,x+width,H-y+10),relative=0,thickness=0)
    return x+width+23

def num(z,d=1):
    return f'{float(z):.{d}f}'.replace('-','−')

def build():
    global page
    TARGET.parent.mkdir(exist_ok=True,parents=True)
    page=Canvas(str(TARGET),pagesize=(W,H),invariant=1,pageCompression=1)
    page.setTitle('What powered SN 2015da?  •  Model comparison and prediction tests')
    page.setAuthor('SN 2015da project')
    page.setSubject('Companion analysis for the Gaia Type IIn discussion draft')
    scores={(r['case'],r['family']):r for r in read(OUT/'comparison.csv')}
    tests={r['family']:r for r in read(OUT/'holdout_by_model.csv')}
    sens={r['case']:r for r in read(OUT/'sensitivity.csv')}
    ir=[r for r in read(OUT/'infrared_rise.csv') if r['case']=='reference' and r['family']=='M3e']
    names={'M3e':'Wind, evolving efficiency','M4c':'Two touching zones','M4':'Two zones, free gap',
           'M3':'Steady wind','M5':'Wind + radioactivity','M2':'Magnetar','M1':'Radioactivity'}
    order=list(names)
    ref=sens['reference']
    z=lambda c,m:float(scores[c,m]['median_logZ'])
    top(1,'01    /    POWER SOURCES','What powered SN 2015da?')
    para(103,'The light curves favor sustained interaction between the ejecta and surrounding gas. In the best-fitting continuous wind, the fraction of dissipated energy radiated by the shock falls by about half. The light curves alone leave the density profile uncertain.',10.7,14.3,end=136)
    heading(157,'How the models compare')
    rows=[]
    for m in order:
        r=scores['reference',m]
        rows.append([names[m],num(r['median_logZ']),num(r['min_logZ'])+' to '+num(r['max_logZ']),
                     num(z('high_resolution',m)),num(z('wide_errors',m))])
    table(177,[L+4,263,394,481,R-5],['Power source','Reference','Three-seed range','Larger runs','Wide errors'],rows,[0],17.1)
    para(318,'Each score is the median log evidence over three seeds. Higher is better within a column. Larger runs double the 4096 particles and 24 sweeps per step. Raising the model errors by a factor of 1.7 cuts the lead over touching zones from '+num(ref['M3e_minus_M4c'])+' to '+num(sens['wide_errors']['M3e_minus_M4c'])+'. Seed scatter and prior choices limit the precision of these rankings.',9.15,12.2,MUTED,end=363)
    plot('light_curves',372)
    para(665,'Points show measurements with their input errors. Some RP errors extend beyond the panel. Lines connect the median of three fitted median fluxes at observed epochs. The fits also use ground-based g, r and i photometry. The infrared curves include a simplified dust echo.',8.9,11.8,MUTED,end=691)
    vals=[float(r['W1_model']) for r in ir]
    para(711,'The leading model underestimates the infrared rise. From day 351 to 518, W1 brightens by a factor of '+num(ir[0]['W1_observed'],2)+'. Ratios of model median fluxes span only '+num(min(vals),2)+'–'+num(max(vals),2)+' across the reference runs.',10,13.2,end=740)
    page.showPage()

    top(2,'02    /    PREDICTION TEST','Can the fit predict the decline?')
    para(103,'We withheld all 52 optical measurements from days 300–650, including the Gaia RP Hα blend. Each model was refitted to 178 measurements. The fit retained the infrared visits during the gap, so this tests interpolation with infrared information.',10.6,14.3,end=135)
    plot('withheld',149)
    para(349,'The shaded interval marks the omitted data. For the evolving-efficiency wind, the orange line connects the medians of the three predictions. Its envelope spans their lowest 16th to highest 84th percentiles in model flux. The teal curve uses all data.',9.1,12.1,MUTED,end=376)
    heading(400,'The relative decline hides an error in brightness')
    rows=[]
    for m in order:
        r=tests[m]
        rows.append([names[m],num(r['median_error'],3),num(r['min_error'],3)+'–'+num(r['max_error'],3),
                     num(r['G_q50'],3),num(r['Ha_q50'],3)])
    table(421,[L+4,276,393,481,R-5],['Power source','Error (mag)','Seed range','G ratio','Hα ratio'],rows,[1],16.3)
    t=tests['M3e']
    para(559,'The error is the median absolute log-flux difference in magnitudes over the 52 omitted points, summarized across seeds. The last two columns give model day-518/day-351 ratios. Linear interpolation of the binned data gives '+num(t['G_observed'],3)+' in G and '+num(t['Ha_observed'],3)+' in Hα.',9.1,12.1,MUTED,end=589)
    para(607,'The evolving-efficiency wind nearly recovers the G ratio but predicts too little light. Its typical absolute error is '+num(t['median_error'],2)+' mag. Touching zones give '+num(tests['M4c']['median_error'],2)+' mag. The full-data ranking therefore gives an incomplete picture of predictive performance.',10.3,13.6,end=640)
    heading(663,'How stable is the transition time?')
    para(683,'For the evolving-efficiency wind, the three reference medians span days '+num(ref['day_min'],0)+'–'+num(ref['day_max'],0)+'. Omitting the infrared gives days '+num(sens['optical']['day_min'],0)+'–'+num(sens['optical']['day_max'],0)+'. With the optical block withheld, they span days '+num(sens['block']['day_min'],0)+'–'+num(sens['block']['day_max'],0)+'. These ranges track variation between seeds. In the first reference run alone, the 16th–84th percentiles for this midpoint are days 510–534.',10.1,13.4,end=739)
    page.showPage()

    top(3,'03    /    PHYSICAL INTERPRETATION','Two histories, the same heating')
    para(103,'A change in the density of the surrounding gas can mimic a change in shock efficiency. The example below uses the highest-likelihood sample from the first reference wind fit. Both solutions conserve momentum and sweep up material continuously.',10.6,14.3,end=135)
    plot('equivalence',149)
    para(431,'The heating curves overlap. A decline in mass per unit radius produces the same heating at fixed efficiency, with different bulk speeds. These speeds refer to a single moving shell and need a line-formation model for comparison with spectra.',9.1,12.1,MUTED,end=458)
    heading(485,'Why the ambiguity persists')
    para(506,'Let P be the conserved shell momentum and Q the heating rate. Choose a constant efficiency η at least as large as the maximum in the wind fit. Subtract the accumulated heat divided by η from the initial kinetic energy to get E(t). The speed is v = 2E/P. The required mass per unit radius is then',10.15,13.7,end=548)
    formula='dM/dr = 2Q / (η v³)'
    text((W-pdfmetrics.stringWidth(formula,'Lead',14.2))/2,570,formula,14.2,'Lead',TEAL)
    para(593,'The alternative keeps the same diffusion time, spectral prescription and dust response. Changing the mass distribution can affect all three in a radiation-hydrodynamic calculation. The equality holds within this simplified model.',10.05,13.5,end=624)
    heading(648,'What to measure next')
    para(669,'Test these velocity histories with independently modeled spectra. Model the color evolution and the first infrared visits jointly before inferring a density break or counting shells. The paired Gaia measurements and dust limits in the Letter stand independently of this comparison.',10.1,13.6,end=704)
    x=link(L,732,'Analysis and data',BASE+'iin_engines/')
    x=link(x,732,'Model equations',BASE.replace('/tree/','/blob/')+'iin_engines/METHODS.md')
    link(x,732,'Discussion Letter',BASE+'iin_review_v2/')
    page.save()
    print(TARGET)

if __name__=='__main__':
    build()
