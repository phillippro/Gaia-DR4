"""Build the printable research summary. Only reads checked compact result tables."""
from evidence import *
from insights import counts,matched,profiles,hold_data,templates,pairs
from reportlab.lib import colors
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from xml.sax.saxutils import escape
import sys,os
W,H=A4
L=43;RGT=W-L;U=RGT-L
ink='#112E42'; ocean='#046C72'; sea='#00877F'; text='#193648'; mid='#476476'; mute='#677F8B'
line='#D0E0E1'; snow='#F1F7F7'; teal='#E3F4F0'; amber='#A84726'; red='#9D3B2D'; paper='#FFFFFF'
PAGES=37
import measured_print as mp
import campaign_print as cp
import extension_print as ep
import extension as ext
def pct(x,n=1):return f'{x*100:.{n}f}%'
def font_files():
    home=Path(os.environ.get('BD_FONT_DIR','/System/Library/Fonts/Supplemental'))
    if not (home/'Arial.ttf').is_file():
        home=Path('/usr/share/fonts/truetype/liberation2')
        return [home/('Liberation'+s+'-'+a+'.ttf') for s in ('Sans','Serif') for a in ('Regular','Bold')]
    return [home/(s+a+'.ttf') for s in ('Arial','Georgia') for a in ('',' Bold')]
for name,file in zip(('Body','Strong','Roman','Title'),font_files()):
    fm.registerFont(TTFont(name,str(file)))
fm.registerFontFamily('Body',normal='Body',bold='Strong')
def wd(s,font,size):return fm.stringWidth(str(s),font,size)
def color(c):return colors.HexColor(c)
def asint(v):return f'{v:,.0f}'
def bf(v):
    if v>=1000:return asint(v)
    if v>=10:return f'{v:.1f}'
    return f'{v:.2f}'
def sky(z):return '%d / %d'%(z['Gaia_A'],z['Gaia_B'])
def gj(k):return one('gl_inner_dates',sample='all_bary',kind=k)
def lum():
    a=get('twin_odds',case='extended') or get('twin_odds',case='robust')
    assert len(a)==1
    return a[0]
def contrast(key):
    r=[a for a in get('reserved_contrasts',obs='RV',tag='rawsegSpline',model=key)
       if '03-05' in a['first'] and '10-20' in a['second'] and f(a,'formal')==50.]
    assert len(r)==1
    return r[0]
def design(n,m,p,num,e):
    r,=[z for z in get('schedule_choices',name=n) if all(f(z,k)==v for k,v in zip('m p visits precision'.split(),(m,p,num,e)))]
    return r
def visit(t,s):
    z=[a for a in forecasts() if a['formal']==t and abs(a['sd']-s)<1.e-8]
    assert len(z)==1
    return z[0]
class Sheet:
    def __init__(self,dest):
        self.c=Canvas(str(dest),pagesize=A4,pageCompression=1,invariant=1)
        self.c.setAuthor('Brown dwarf companion analysis')
        self.c.setTitle('Which body is moving? A joint search for companions to brown dwarfs')
        self.c.setSubject('Gaia epoch astrometry, relative imaging and resolved velocities')
        self.n=0;self.tail=0;self.draft='--draft' in sys.argv;self.notes=[]
    def rect(self,x,t,w,h,col):
        c=self.c;c.setFillColor(color(col));c.rect(x,H-t-h,w,h,stroke=0,fill=1)
    def rule(self,x,y,z,t,col=line,lw=.55):
        c=self.c;c.setStrokeColor(color(col));c.setLineWidth(lw);c.line(x,H-y,z,H-t)
    def dot(self,x,y,r=2.4,col=ocean):
        c=self.c;c.setFillColor(color(col));c.circle(x,H-y,r,stroke=0,fill=1)
    def txt(self,x,y,s,sz=9,font='Body',col=text,align='left',bound=0,link=None):
        s=str(s);c=self.c
        d=wd(s,font,sz)
        if bound and d>bound+.05:raise AssertionError((self.n,s,d,bound))
        if align=='right':x-=d
        if align=='center':x-=d*.5
        assert x>6 and x+d<W-5 and 8<y<H-8,(s,x,y)
        c.setFont(font,sz);c.setFillColor(color(col));c.drawString(x,H-y,s)
        if link:
            box=(x,H-y-2,x+d,H-y+sz)
            if isinstance(link,int):c.linkRect('Open section',f'p{link}',box,relative=0,thickness=0)
            else:c.linkURL(link,box,relative=0,thickness=0)
    def para(self,y,s,x=L,w=U,size=10.4,leading=15,col=text,font='Body',markup=False):
        st=ParagraphStyle('plain',fontName=font,fontSize=size,leading=leading,textColor=color(col),allowWidows=0,allowOrphans=0,splitLongWords=0,spaceShrinkage=0.)
        p=Paragraph(s if markup else escape(s),st)
        width,h=p.wrap(w,999)
        assert min(t[0] for t in p.blPara.lines)>-.3 if p.blPara.kind==0 else True
        p.drawOn(self.c,x,H-y-h)
        self.mark(y+h)
        return y+h
    def mark(self,y):
        self.tail=max(self.tail,y)
        if y>792:
            if self.draft:self.notes.append((self.n,int(y)))
            else:raise AssertionError((self.n,y,'vertical capacity'))
    def page(self,tag,title,lead,hero=False):
        if self.n:
            print(self.n,round(self.tail,1));self.c.showPage()
        self.n+=1;self.tail=0
        self.c.bookmarkPage('p'+str(self.n));self.c.addOutlineEntry(title,'p'+str(self.n),level=0)
        self.rect(L,30,7,7,ocean)
        self.txt(L+13,37,'BROWN DWARF COMPANIONS',8.2,'Strong',ink)
        self.txt(RGT,37,tag.upper(),8.2,'Strong',ocean,'right')
        self.rule(L,48,RGT,48,line,1)
        self.rule(L,802,RGT,802)
        self.txt(L,818,ext.DAY+'   /   Combined analysis',8.2,'Body',mid)
        self.txt(RGT,818,f'{self.n:02d}   /   {PAGES}',8.2,'Strong',ink,'right')
        if self.n>1:self.txt(W*.52,818,'Return to overview',8.2,'Body',ocean,'center',link=1)
        self.txt(L,96 if hero else 90,title,29 if hero else 23,'Roman',ink,bound=U)
        return self.para(110 if hero else 103,lead,size=12.2 if hero else 11.4,
                         leading=17.3 if hero else 16.1,col=mid)
    def section(self,y,s):
        self.txt(L,y+13,s,13.1,'Strong',ink,bound=U)
        return y+22
    def note(self,y,s):
        return self.para(y,s,size=8.9,leading=12.5,col=mid)
    def call(self,y,tag,s,w=U):
        c=self.c;c.saveState()
        st=ParagraphStyle('box',fontName='Body',fontSize=10.2,leading=14.4,textColor=color(ink),spaceShrinkage=0.)
        p=Paragraph(escape(s),st)
        _,h=p.wrap(w-32,999)
        self.rect(L,y,w,42+h,teal)
        self.rect(L,y,2.6,42+h,ocean)
        self.txt(L+15,y+18,tag.upper(),8.2,'Strong',ocean,bound=w-32)
        p.drawOn(c,L+15,H-y-h-28)
        c.restoreState();self.mark(y+42+h)
        return y+42+h
    def table(self,y,widths,data,left=(0,),size=9.3,rh=21,hs=8.1,highlight=(),emph=()):
        widths=[a*U/sum(widths) for a in widths]
        x=L
        for i,row in enumerate(data):
            assert len(widths)==len(row),(row,len(widths))
            t=y+rh*i
            if i==0:self.rect(L,t,U,rh,ink)
            elif i in highlight:self.rect(L,t,U,rh,teal)
            elif i%2==0:self.rect(L,t,U,rh,snow)
            x=L
            for j,(s,w) in enumerate(zip(row,widths)):
                align='left' if j in left else 'right'
                a=x+6 if j in left else x+w-6
                sz=hs if not i else size
                ft='Strong' if not i or j in emph or (i in highlight and j==0) else 'Body'
                col=paper if not i else ocean if j in emph or i in highlight else ink
                self.txt(a,t+rh*.5+sz*.34,s,sz,ft,col,align,bound=w-11)
                x+=w
        y+=len(data)*rh;self.rule(L,y,RGT,y)
        self.mark(y)
        return y
    def caption(self,y,s):return self.note(y+6,s)
    def save(self):
        print(self.n,round(self.tail,1),self.notes[:8]);assert self.n==PAGES
        self.c.save()


def cover(s):
    n=counts()
    r=one('overview',id='206893');chart=profiles()
    y=s.page('01   /   Evidence survey','Which body is moving?',
             'We find no secure new exomoon. We rank 86 systems and treat CD−35 2722, Gl 229 and the blended J2325 primary separately.',True)
    y+=20
    s.rect(L,y,U,72,ink)
    for i,(v,k) in enumerate([(n['N'],'Systems'),(n['X'],'Two Gaia tracks'),(asint(n['total']),'Gaia transits'),(ext.base_info()[0],'Ranked comparisons')]):
        x=L+15+i*U/4
        if i:s.rule(x-15,y+14,x-15,y+58,'#446374')
        s.txt(x,y+34,v,22,'Roman',paper)
        s.txt(x,y+54,k,9.2,'Body','#BDDAD5')
    y=s.section(y+93,'A velocity signal in CD−35 2722 B')
    y=s.para(y,'The roughly 170-day signal depends on how changes in line shape enter the model. These four fits use the same 22 nights and allow for an additional planet on the star.')
    y+=19
    x0,x1=L+175,RGT-64
    def X(v):return x0+(math.log10(v)+2.)*(x1-x0)/5.
    for v in [.01,.1,1,10,100,1000]:
        s.rule(X(v),y-3,X(v),y+94,mid if v==1 else line,1.1 if v==1 else .6)
        s.txt(X(v),y+107,str(v),8.6,'Body',mid,'center')
    for i,j in enumerate([0,1,4,7]):
        z=chart[j];t=y+10+23*i
        c=ocean if j!=4 else amber
        s.txt(L,t+3,z['name'],9.6,'Strong' if j==4 else 'Body',ink)
        s.rule(X(z['lo']),t,X(z['hi']),t,c,2.2)
        s.dot(X(z['mixed']),t,3.8,c)
        s.txt(RGT,t+3,odds(z['mixed']),10.1,'Strong',c,'right')
    y=s.note(y+119,'Satellite Bayes factor on a log scale. The line at 1 marks equal support. Whiskers span repeated calculations. The 24-night comparison on page 5 includes one more velocity difference.')
    y=s.section(y+18,'HD 206893 distinguishes host assignment from detection')
    y=s.para(y,f"The stellar velocities and absolute motion favor B by {matched()[0]['geometric_BA']:.2f} to one for the same imposed displacement. In the physical search, adding a satellite to the known system gives a Bayes factor of {f(r,'B0'):.3f}. If a further stellar planet is allowed, it gives {f(r,'AB_A'):.3f}. Neither fit requires a new companion.")
    y=s.call(y+16,'Where the observations constrain satellites',
        'At 600 days on HD 206893 B the conditional 99% upper mass is 0.80 Jupiter masses for circular orbits. An eccentric orbit can hide one Jupiter mass. In ε Indi, allowing both dwarfs to wobble weakens the limits. See pages 32–36.')
    y=s.section(y+12,'In this report')
    items=['Host assignment','Stellar transits','Gaia compression','CD−35 2722 B','Line asymmetry','Injection tests','Line sensitivity','Interacting orbits','Proposed dates','Survey I','Survey II','Imaging controls','Two host tests','Mass constraints','Resolved pairs','Gl 229 B','Observing programs','34 wide pairs','Host or detection?','HIP 54597','Multiple systems','J1351 velocities','Two velocity series','J1316 dips','Timing and Gaia','Rotating surfaces','Seven visits','Cancel stellar motion','14 new forecasts','Blind recovery','Peak tests','Physical stellar orbit','Two brown dwarfs','Interacting examples','Four B velocities','Sources and priors']
    assert len(items)==PAGES-1==36
    for i,label in enumerate(items):
        x=L+U/4*(i//9);t=y+8+(i%9)*10.1
        s.txt(x,t,'%02d'%(i+2),8.7,'Strong',ocean)
        s.txt(x+18,t,label,8.9,'Body',ink,link=i+2,bound=U/4-20)
    s.mark(y+8+8*10.1+3)

def primary(s):
    y=s.page('02   /   Host assignment','The sign of the displacement',
        'In B minus A, a displacement of the star is subtracted. The same angular track can be copied onto B with the opposite sign. Other observables break that symmetry.')
    y=s.table(y+18,[195,155,156],[['Observable','Planet around A','Companion around B'],
        ['Gaia along-scan position of A','A motion projected','No direct term'],
        ['Gaia along-scan position of B','No direct term','B motion projected'],
        ['B relative to A','Subtract A motion','Add B motion'],
        ['A third body c relative to A','Subtract A motion','No direct term'],
        ['Resolved velocity','Changes A','Changes B']],left=(0,1,2),size=9.4,rh=21)
    y=s.caption(y,'At fixed subsystem masses and wide orbit. Gaia measures the centre of light. Flux from a luminous secondary can suppress or reverse the apparent displacement. A blend can change both measurements.')
    y=s.section(y+17,'HD 206893 A has usable Gaia epoch astrometry')
    y=s.para(y,'A DNS lookup failed on the first retrieval. The local batch a102.parquet already contained Gaia source 6843672087120107264. Of 96 transits, 56 passed the working quality cut, with 476 individual CCD measurements. The replay matched all 56 transit identifiers to the earlier reduction. The largest position difference was 0.000187 mas. B has no separate absolute track in this fit [4, 5].')
    y=s.section(y+17,'Reassign the same apparent motion to either host')
    y=s.para(y,'Give both hypotheses the same B minus A orbit. Refit the other orbits and measurement offsets in each of the 16 combinations of Gaia, Hipparcos, stellar velocities and the relative astrometry of c. The measured series includes 51 Gaia stellar velocities.')
    z=matched()
    hdr=['Selection','A / 0','B / 0','B / A','Gaia','Hip.','RV A','c − A','Total']
    vals=[[a['name']+(' *' if a['caution'] else '')]+[digits(a[k],3 if k!='geometric_BA' else 2) for k in 'A0 B0 geometric_BA gaia hip rv image_c lnBA'.split()]for a in z]
    y=s.table(y+14,[115,51,49,51,50,49,49,48,50],[hdr]+vals,rh=21,size=9,highlight=(1,))
    y=s.caption(y,'The first three numeric columns give model ratios. The last five give contributions to ln(B/A) and their sum. We average all orders of adding the four data sets. The geometric mean of B/A can differ slightly from the ratio of the separate estimates. The asterisk signals numerical sensitivity.')
    y=s.call(y+16,'A rejection of motion on A can drive the host ratio',
        'The shared test enforces both orbital size limits. The other two impose a signal with those restrictions lifted. At 277.59 d the assumed mass fraction on B is 1.2–2.6%. The known system alone predicts the measurements about as well as adding that orbit on B.')
    y=s.note(y+8,'Throughout, 0 denotes the known system. A or B adds an orbit around that host. AB adds one around each. AB/A tests for an extra satellite when a further stellar planet is allowed. The host transfer is conditional on the stated common prior. The physical search on page 1 uses separate priors.')

def transit_page(s):
    rows=hold_data(True);a=rows[0]
    y=s.page('03   /   Predicting the star','Stellar motion without a new planet',
        'Fit the known orbits to the other observations and predict the Gaia positions of A. Each visit measures a different projection. The frame, proper motion, parallax and color terms are fitted out.')
    y=s.section(y+15,'HD 206893 A    /    56 along-scan measurements')
    t=y+10;left=L+40;right=RGT-8
    x=lambda z:left+(z-56900.)*(right-left)/2100.
    ylim=math.ceil(2.*max(max(abs(r[1])+r[4],abs(r[2]))for r in a['trace']))/2.
    Y=lambda v:t+70-68*v/ylim
    for k in [-1.,-.5,0.,.5,1.]:
        b=k*ylim
        s.rule(left,Y(b),right,Y(b),mute if b==0 else line)
        s.txt(left-8,Y(b)+3,digits(b,2),8.3,'Body',mid,'right')
    for j,m in enumerate([57023,57388,57754,58119,58484,58849]):
        s.txt(x(m),t+156,2015+j,8.3,'Body',mid,'center')
    for date,v,m,d,e,*_ in a['trace']:
        s.rule(x(date),Y(v-e),x(date),Y(v+e),'#6CA59E',.9)
        s.dot(x(date),Y(v),2.35,ocean)
        s.dot(x(date),Y(m),1.55,amber)
    for k,(c,name)in enumerate([(ocean,'Measured position and 1σ error'),(amber,'Predicted by the known orbits')]):
        s.dot(L+63+205*k,t+173,2.7,c)
        s.txt(L+72+205*k,t+176,name,8.9,'Body',mid)
    y=s.note(t+187,'Vertical axis in milliarcseconds. The RMS drops from 371 to 65 µas after subtracting the prediction. Gaia usually sees the wide stellar orbit clearly. A dark satellite around the companion has no direct signature in these stellar positions.')
    y=s.section(y+14,'How often do simulated residuals exceed the real peak?')
    data=[['Star','Visits','Before','After','Scatter p','Peak p','Fraction p']]
    for r in rows:
        data.append([r['system'],r['n'],digits(r['obs']*1000,0),digits(r['after']*1000,0)]+[digits(r[k],3) for k in ('p_chi','p_peak','frac_tail')])
    y=s.table(y,[111,52,65,58,75,70,77],data,highlight=(1,),size=9.0,rh=16.8)
    y=s.caption(y,'Before and after are RMS in µas. The last three columns compare the total mismatch, the largest residual peak over 10–1,000 d, and the peak as a fraction of total scatter. Values close to one can indicate conservative errors. The PZ Tel test uses a stricter transit cut than the survey row.')
    y=s.note(y+9,'HR 7672 has unusually high scatter but an ordinary peak fraction. At 277.59 and 500 d the fixed-period tail fractions for HD 206893 are 0.531 and 0.386. These are simulation probabilities under the assumed noise model.')

def compression_page(s):
    y=s.page('04   /   What Gaia retains','Epochs preserve the period information',
        'A position and proper-motion summary can help identify a specified orbit. Without its period, the dates and scan angles often decide whether the search recovers it.')
    y=s.section(y+21,'HD 206893 A    /    A 100 µas displacement at 500 days')
    z=one('held_transfer',hd='206893',J=0.03,amp=100.,period_days=500.)
    y=s.para(y,'Inject a stellar orbit into the withheld visits. Use every visit or three overlapping summaries of those visits, preserving their covariance. Assume a 30 µas shared error.')
    t=y+24;left=L+142;right=RGT-45
    X=lambda a:left+(right-left)*a
    for j in range(5):
        u=j/4
        s.rule(X(u),t-2,X(u),t+139,line)
        s.txt(X(u),t+154,pct(u,0),8.3,'Body',mid,'center')
    for j,(h,k) in enumerate([('Known waveform','classify'),('Blind detection','det'),('Period recovery','recover')]):
        py=t+j*48
        s.txt(L,py+22,h,9.4,'Strong',ink)
        for i,u in enumerate([k,'series_'+k]):
            q=f(z,u);c=ocean if not i else '#96BFB8'
            s.rect(left,py+3+i*16,(right-left)*q,12,c)
            s.txt(RGT,py+13+i*16,pct(q),8.9,'Strong' if not i else 'Body',ocean if not i else mid,'right')
    for j,(k,c) in enumerate([('Individual visits',ocean),('Three linked summaries','#96BFB8')]):
        s.rect(L+119+j*135,t+173,10,7,c)
        s.txt(L+134+j*135,t+180,k,9,'Body',mid)
    y=s.note(t+192,'The blind test uses a nominal 1% threshold after searching all periods. Period recovery also requires a period within 10% of the injected value. The three-summary detection rate spans 24–45% across the repeated fits.')
    y=s.section(y+19,'Median period recovery across 13 stars')
    rows=[['Period (days)','Epochs, 30 µas','Summaries, 30 µas','Epochs, 80 µas','Summaries, 80 µas']]
    for p in sorted({f(v,'period_days') for v in load('held_transfer_periods')}):
        z=[one('held_transfer_periods',amp=100.,period_days=p,J=j) for j in (.03,.08)]
        rows.append([f'{p:g}']+[pct(f(a,k)) for a in z for k in ['recover_mid','series_recover_mid']])
    y=s.table(y+1,[83,94,112,102,119],rows,size=9.15,rh=18.1,highlight=(7,))
    y=s.caption(y,'All rows use a 100 µas reflex semimajor axis. The two noise levels apply to displacements shared by nearby visits. The known-system distribution is estimated using the other observations.')
    y=s.call(y+13,'What this experiment isolates',
        'Only the stellar sky positions receive the injected signal. A real orbit also affects velocities and relative images. The simultaneous fit tests the measured data in all channels.')

def discovery(s):
    a,b,c=cd()
    y=s.page('05   /   CD−35 2722 B','The 24-night rigid-spectrum fit',
        'Of 22 public observing nights, 21 overlap the published set of 23. The union contains 24 distinct nights. We also fit two Gaia tracks and relative images [1–3].')
    y=s.para(y+15,'The two publication-only velocities on 11 January and 10 February 2026 have their own common zero point. Together they add one difference. We use equal prior weights for seven noise models. Each extraction uses the same observation dates.')
    y=s.table(y+15,[128,51,57,61,56,62,94],[['Extraction','A / 0','B / 0','AB / A','B / A','Mixed','104–123 d']]+[
        [r['name']]+[bf(r[k]) for k in ['BF_A0','BF_B0','BF_AB_A','BF_BA','BF_mixed']]+[pct(r['alias110'],2)] for r in (a,b,c)],highlight=(1,),emph=(5,))
    y=s.caption(y,'Mixed gives (Z_B + Z_AB) / (Z_0 + Z_A) with equal prior odds of a stellar planet. The final column is the probability of the short-period range conditional on a companion. Z is the likelihood integrated over model parameters.')
    y=s.section(y+16,'Which periods fit the velocities?')
    top=y+16;bottom=top+92;x0=L+9;x1=RGT-10
    X=lambda p:x0+(p-80.)*(x1-x0)/150.
    series=(a,b,c);cols=[ocean,'#4D699F',amber]
    ymax=max(u[2] for r in series for u in r['bins'] if 80<=u[0]<=230.)
    for lo,hi,col in [(104,123,'#FBF0E8'),(150,200,teal)]:s.rect(X(lo),top,X(hi)-X(lo),92,col)
    for r,col in zip(series,cols):
        v=[(X(p),bottom-h/ymax*88) for p,raw,h in r['bins'] if 80<=p<=230]
        for (x,t),(xx,b0) in zip(v,v[1:]):s.rule(x,t,xx,b0,col,1.4)
    s.rule(x0,bottom,x1,bottom,mid,.7)
    for p in [80,100,120,140,160,180,200,220]:
        s.txt(X(p),bottom+13,p,8.4,'Body',mid,'center')
    for j,r in enumerate(series):
        x=L+14+j*U/3;s.rule(x,bottom+32,x+17,bottom+32,cols[j],2.1)
        s.txt(x+22,bottom+35,r['name'],8.9,'Body',ink)
    y=s.note(bottom+45,'Period in days. The curves show smoothed probability per equal log-period bin on a common scale. Only 80–230 days of the 10–800 day search are shown. Shading indicates the two ranges used for predictions.')
    y=s.section(y+16,'Parameters conditional on a companion')
    y=s.table(y,[188,149,168],[['Joint spectrum','Median','16th–84th percentiles']]+[
        [lab,digits(a[k+'50'],d),digits(a[k+'16'],d)+' to '+digits(a[k+'84'],d)]
        for lab,k,d in [('Period (days)','Pb',1),('Mass (Jupiter masses)','ms',2),('Velocity semiamplitude (m/s)','Kb',0),('Reflex semimajor axis (mas)','alphaB',3)]],rh=18.7)
    h=held()
    y=s.para(y+14,f"In the 22-night joint extraction, the sky data alone change the evidence ratio by a factor of {a['sky_factor']:.3f}. We rebuilt the spectral template and refitted the orbit with one season withheld at a time. The three predictive factors are {h[0]['held_factor']:.1f}, {h[1]['held_factor']:.1f} and {h[2]['held_factor']:.1f}. The tests share training data and cannot be multiplied.")
    y=s.note(y+11,'Variability in atmospheric features, telluric lines and instrument drift can bias the recovered velocities. The lower support in the synthetic template is a reason to seek new observations.')

def cd_plan(s):
    a,b,c=forecasts()[:3]
    y=s.page('10   /   Observing test','A velocity difference to measure',
        'These forecasts assume a rigid spectrum with a stable reference. Subtract the velocity of CD−35 2722 B on 5 March 2027 from its velocity on 20 October 2027.')
    y=s.section(y+20,'Predicted difference in m/s')
    x0=L+132;x1=RGT-56
    X=lambda p:x0+(p+540.)/1290.*(x1-x0)
    t=y+17
    for p in (-400,-200,0,200,400,600):
        s.rule(X(p),t-5,X(p),t+86,mid if not p else line,.9 if not p else .5)
        s.txt(X(p),t+100,p,8.5,'Body',mid,'center')
    for i,(key,lab,col) in enumerate([('peak','150–200 days',ocean),('alias','104–123 days',amber),('none','No companion',mid)]):
        r=contrast(key);v=t+10+i*32
        a0,b0,u,h,z=[f(r,'observation'+k) for k in ('05','16','50','84','95')]
        s.txt(L,v+3,lab,9.7,'Strong',ink)
        s.rule(X(a0),v,X(z),v,col,1.1);s.rule(X(b0),v,X(h),v,col,4)
        s.dot(X(u),v,4.4,col);s.dot(X(u),v,1.6,paper)
        s.txt(RGT,v+3,f"{u:+.0f}",10.1,'Strong',col,'right')
    y=s.note(t+112,'Dots and values at right are medians. Thick and thin segments span the central 68% and 90%. The calculations include the noise inferred from the joint spectrum and 50 m/s formal error per night.')
    v,w=[contrast(k) for k in ['peak','alias']]
    y=s.para(y+12,f"The chance of a positive change is {pct(f(v,'p_positive'))} under the longer period and {pct(f(w,'p_positive'))} under the shorter period. These distributions overlap. Two visits alone cannot establish the orbit.")
    y=s.section(y+17,'Six velocity visits and two possible pairs of images')
    y=s.para(y,'Proposed Paranal dates in 2027 are 5 and 20 January, 5 March, 5 September, 20 October and 20 December. Each design below includes all six velocity measurements. Images would measure B relative to A.')
    rows=[['Precision per sky axis','Dates for images','Power vs 0 on B','Power vs alias']]
    for r,lab in zip([a,b,c],['Spectra only','100 µas','30 µas']):
        rows.append([lab,{'Spectra only':'—','100 µas':'5 Sep and 5 Nov','30 µas':'5 Sep and 20 Oct'}[lab],pct(r['B_TP1_mid']),pct(r['peak_TP1_mid'])])
    y=s.table(y+14,[141,142,116,106],rows,left=(0,1),highlight=(2,))
    y=s.caption(y,'Each power uses a separate test calibrated at a nominal 1% false-positive rate. The first comparison searches for a companion. The second assumes one exists and distinguishes the two period ranges.')
    y=s.call(y+18,'When the rigid model holds',
        'In this experiment 100 µas images in September and November help distinguish the alternatives. The 30 µas forecast is optimistic. For a test that allows line-shape changes, use the seven dates on page 28 and evaluate the calibration with standards.')
    y=s.note(y+13,'The dates were selected using simulated data. Visibility checks do not guarantee access or precision. Record instrument settings, simultaneous reference measurements, exposure times and quality cuts before inspecting the result.')


def profiles_page(s):
    z=profiles()
    y=s.page('06   /   CD−35 2722 B','What moved the spectral lines?',
        'A planet around A cannot directly shift the spectrum of B by this amount. An orbit around B could do it. Atmospheric and instrumental changes can also move a fitted line centre.')
    y=s.section(y+18,'A controlled comparison on 22 nights')
    y=s.para(y,'Fit a separate shift in each spectrum. A second model allows symmetric and asymmetric changes to the line shapes. We then test whether the remaining velocity tracks either change. All fits propagate the covariance of the measured shifts and shapes.')
    rows=[['Velocity model','B / 0','AB / A','Mixed','Repeat range']]
    for r in z:
        rows.append([r['name']]+[odds(r[k]) for k in ['B0','ABA','mixed']]+[odds(r['lo'])+' – '+odds(r['hi'])])
    y=s.table(y+14,[172,74,70,70,119],rows,rh=21,highlight=(5,),emph=(3,))
    y=s.caption(y,'The rows are alternative reductions of overlapping exposures. Width only and asymmetry only refer to the velocity response. Fixed slopes set both responses to zero. The repeat range is a numerical check on the mixed factor.')
    y=s.section(y+17,'The odd part of the line profile changes the conclusion')
    y=s.para(y,'With a fixed rest spectrum the motion looks periodic. Fitting line changes but fixing both responses to zero strengthens the orbital preference. Letting the velocity depend on asymmetry brings the factor below one. Under the same empirical shape model, the fit that learns both responses is better supported by 13.4 log units, averaging over the two satellite hypotheses.')
    y=s.para(y+11,'Measurements from the two telescope positions agree closely on the odd shape change. Using other wavelengths to predict velocity still gives a strong relationship. An external synthetic spectrum gives a weaker one. Correcting for asymmetry may remove part of a real orbital shift.')
    y=s.call(y+17,'What a fixed prior would imply',
        'For illustration, a prior satellite probability of 1% rises to about 43% in the rigid fit and falls to 0.04% in the empirical coupled fit. The same target and prior can lead to very different answers. These values omit any adjustment for selection after the discovery.')
    y=s.note(y+12,'The 22-night experiment separates line changes from bulk shifts using a fitted spectrum. Its evidence normalization depends on the shape basis. Only comparisons using the same measured contrasts have a shared normalization.')

def test_page(s):
    y=s.page('07   /   Testing the spectrum','Does the proposed orbit survive?',
        'Measure the signed velocity amplitude at the published 171.112-day waveform. Protect that direction while estimating how velocity responds to the other variations in the spectra.')
    y=s.section(y+18,'Velocity amplitude at a common phase, in m/s')
    c=templates()
    def point(v):return f"{v['K_one']:.0f} ± {v['sd_one']:.0f}"
    rows=[['Reduction','Same 21 nights','All nights','Omit four lows']]+[[a[0]['name']]+[point(q)for q in a] for a in zip(*(v['entries']for v in c))]
    y=s.table(y+2,[168,111,102,125],rows,highlight=(3,),rh=20.4)
    y=s.caption(y,'Uncertainties are one standard deviation. There are 23 published dates and 22 re-extracted nights. The four low velocities were identified after looking at the data. The phase was selected in the published analysis [1, 2].')
    y=s.section(y+17,'Artificial signals in 562,376 real pixels')
    y=s.para(y,'Insert a known velocity shift, a distortion that conserves the full line centroid, or both. Keep the sky residuals and measurement errors. Fit each sign and take half the difference to estimate how much of the imposed signal passes through the reduction.')
    rows=[['Injected variation','Rigid RV','Odd shape','Coupled RV','Protected RV']]
    for lab,k in [('Velocity of 318 m/s','V'),('Odd distortion only','odd50'),('Both with same phase','mixed'),('Opposite phases','opposed')]:
        a=one('cd_clock_phase_response',experiment=k,extraction='standard')
        b=one('cd_clock_phase_response',experiment=k,extraction='d50_s075')
        d=one('cd_clock_response',experiment=k,extraction='d50_s075',held='all')
        q=one('cd_clock_protected_response',experiment=k,extraction='d50_s075')
        vals=[f(a,'velocity_change'),f(b,'odd_change'),f(d,'K_one_change'),f(q,'K_one_change')]
        rows.append([lab]+[f'{x:+.0f}'.replace('-','−')for x in vals])
    y=s.table(y+12,[160,76,80,93,103],rows,rh=19.8,highlight=(1,2))
    y=s.caption(y,'Responses in m/s. The odd input has a 650 m/s shape coefficient. The coupled RV uses an amplitude prior with scale 250 m/s. The protected RV estimates the shape response outside the orbital waveform.')
    y=s.call(y+15,'Why the sign matters',
       'The observed rigid velocity coefficient is +222 m/s and the measured odd term is −864 m/s. The shape-only control that generates a positive velocity also produces a positive odd term. This distortion by itself cannot explain both observed signs.')
    y=s.note(y+12,'Slow modulation at 10–300 days is preferred to a coherent 2–15.6 hour sinusoid by 7.36 log units in rigid velocities. The odd shape measurement also prefers slow changes by 9.20. Evolving atmospheric features and calibration errors remain alternatives.')

def print_group(s,first):
    a=coverage();rows=[['System','Days','Gaia A / B','A / 0','B / 0','AB / A']]
    z=a[:28] if first else a[28:55]
    assert all((r['sample']in ('Imaging','Resolved'))==first for r in z)
    y=s.page('11   /   Survey I' if first else '12   /   Survey II',
        'Imaged companions and resolved systems' if first else 'Other pairs with two absolute tracks',
        'The first 20 systems have an absolute Gaia track of A. The last eight have separate series for both components. Each row shows one reference comparison.' if first else
        'These rows include 25 further targets and the two nearby pairs of brown dwarfs. The periods and masses assumed for a satellite depend on the individual system.')
    y=s.note(y+11,'The columns A/0 and B/0 add an orbit on one side. AB/A adds a satellite when an additional orbit is already allowed on A. Gaia counts are accepted transits. A dagger flags a numerical caution in at least one model ratio.')
    for r in z:
        rows.append([r['system']+(' †' if int(r['numeric_check']) and r['B0'] is not None else ''),r['period_days'],sky(r)]+[odds(r[k])for k in ('A0','B0','AB_A')])
    n=['206893','cd'] if first else ['g210','indi']
    y=s.table(y+12,[171,75,80,58,59,65],rows,rh=17.5,hs=8.25,size=9.0,highlight=tuple(i+1 for i,r in enumerate(z)if r['id'] in n))
    if first:
        y=s.caption(y,'Gl 229 requires the separate binary analysis on page 17. HD 4113 C is the target. The CD−35 2722 entry uses the rigid 24-night series. The profile-dependent comparison on page 6 changes the interpretation.')
        y=s.note(y+8,'The HD 206893 fit replaces published locations with 22 GRAVITY fields. HD 13724 depends on a stellar velocity drift model. The full index records the data choices, prior ranges and source of every ratio.')
    else:
        y=s.caption(y,'For ε Indi, A and B here label Ba and Bb. For HD 221356 the target is D. The HD 89744 reference includes both stellar orbits. Conditional tests of the two brown dwarfs in ε Indi are on page 15.')
        y=s.note(y+8,'G 239−25 B is probably stellar. Several other masses and associations are uncertain. Three further pairs with severe blending were excluded. The selected sample cannot measure a population occurrence rate.')
        y=s.note(y+8,'Use results/overview.csv to identify the two Gaia source numbers, exact fit definition, numerical flags and source table of each comparison. The interactive report also accepts Gaia IDs in the search field.')

def limits_page(s):
    y=s.page('15   /   Massive companions','Where the data can exclude an orbit',
       'A factor near one across a large prior can hide a strong constraint at a specific period and mass. These tests are conditional on the chosen intervals, mass scale and calibration.')
    y=s.section(y+17,'ε Indi    /    1–1.8 Jupiter masses at 60–130 days')
    y=s.para(y,'Fit both brown dwarfs, including orbital interactions. A value below one favors the binary alone. The last two rows change one parameter range at a time, retaining all the observations.')
    rows=[['Measurements','On Ba / binary','On Bb / binary']]
    for k,t in [('gaia','Gaia alone'),('naco','Gaia and NACO'),('jovian','All observations'),('early','All, shorter periods of 10–40 d'),('sub','All, lower mass of 0.3–1 Jupiter mass')]:
        rows.append([t]+[digits(f(one('indi_mass_comparison',side=m,key=k),'bf'),4)for m in ['Ba','Bb']])
    y=s.table(y+13,[254,126,126],rows,rh=20.2,highlight=(3,))
    y=s.caption(y,'NACO provides most of the improvement over Gaia in the stated range. Different CCD weights weaken the Ba result. The data were used to investigate these ranges, so a trial-selected bound needs an independent check.')
    y=s.section(y+17,'Period recovery in 25 other systems with two tracks')
    y=s.para(y,'At a satellite fraction of 10% and periods of 100–300 days, the median correct host and period recovery is 2.2%. The five most sensitive paired targets in this test are below. The final column uses a separate B-only threshold with an additional stellar planet present.')
    rows=[['Target','Mass of B','10–30 d','30–100 d','100–300 d','Plus planet']]
    for r in pairs()[:5]:
        rows.append([r['name'],digits(r['m_host_Mj'],1)]+[pct(r[k])for k in ('period_10','period_30','period_100','planet_period_100')])
    y=s.table(y+12,[161,66,57,70,75,76],rows,rh=19.5,highlight=(1,))
    y=s.caption(y,'Mass scales in Jupiter masses. For G 210−26, adopting 75 Jupiter masses instead gives AB/A of 0.024 for a 4–5 Jupiter mass satellite at 100–300 days. Alternative models give 0.013 to 0.057.')
    y=s.call(y+16,'A large peak may exceed the physical signal',
        'At the assumed masses and noise levels, a dark satellite with a mass fraction up to 10% cannot account for the full largest peak in 24 of 25 systems. G 239−25 is the exception, but simulated Gaussian noise exceeds its peak 57% of the time.')
    y=s.note(y+12,'The peak bound permits e up to 0.8 and a frequency within half an inverse baseline of the peak. A smaller signal could still be present. On HD 107692 a few asymmetric Gaia images control the apparent preference for a massive satellite.')

def gq_rows():
    lab='all4' if get('gq_prediction',tag='all4') else 'off1'
    q=[]
    for version,sd,code in [('published','0.0','Published ellipse'),(lab,'0.2','Field with 0.2 mas'),(lab,'0.5','Field with 0.5 mas'),(lab,'1.0','Field with 1 mas')]:
        extra={} if version=='published' else dict(task=0,noise='main')
        q.append([code]+[one('gq_prediction',tag=version,sd=sd,edge=t,**extra) for t in ('B0','AB_A')])
    return lab,q
def field_page(s):
    y=s.page('13   /   Relative imaging','Checking individual visits',
        'A single interferometric observation can have several possible positions. We score the full likelihood over the sky when a single maximum would discard alternatives.')
    y=s.section(y+17,'HD 4747 B and the speed of an orbit')
    u=one('kinematics',name='broad')
    y=s.para(y,f"Two preferred positions separated by {f(u,'dt'):.2f} days differ by {f(u,'distance'):.2f} mas. Even adding conservative bounds on the wide orbit, a stellar planet and a body around B gives only {f(u,'total_max'):.2f} mas under the adopted mass and distance bounds. The two maxima cannot both describe this physical motion. Other interference peaks or calibration errors need to be retained.")
    rows=[['System','Gaia A','A / 0','B / 0','AB / A']]
    for x in ['4747','206893','13724','984','190406','72946']:
        q=one('overview',id=x)
        rows.append([q['system'],q['Gaia_A']]+[digits(f(q,k),3)for k in ('A0','B0','AB_A')])
    y=s.table(y+12,[170,79,82,83,91],rows,rh=17.9,highlight=(2,))
    y=s.caption(y,'Reference fits include stellar velocities, relative imaging and the reconstructed fields. HD 206893, HD 4747, HD 984 and HD 72946 include velocities of B. HD 13724 is sensitive to the stellar drift model.')
    y=s.section(y+16,'GQ Lup B with one visit withheld')
    lab,q=gq_rows()
    count='all four science pointings' if lab=='all4' else 'one science pointing'
    y=s.para(y,f"We removed both coordinates of the MJD 59805 visit, predicted the position under each hypothesis, then evaluated alternative reductions of that visit. The field uses {count} with five stellar references. Each trial registration uncertainty is per coordinate.")
    vals=[['Treatment','Change to B / 0','New B / 0','Change to AB / A','New AB / A']]
    vals.append(['Without visit','—',digits(f(q[0][1],'before'),3),'—',digits(f(q[0][2],'before'),3)])
    for title,a,b in q:
        vals.append([title]+[digits(f(r,k),3) for r in (a,b) for k in ['predictive','after']])
    y=s.table(y+14,[143,91,73,107,86],vals,highlight=(3,),rh=19.5)
    y=s.caption(y,'Changes are multiplicative predictive factors for the omitted date. Rows are alternatives. The full field includes a 10% uniform failure term. The independent numerical integrations can differ slightly from the survey estimates.')
    y=s.section(y+16,'HD 4113 C with the known stellar planet included')
    z=load('both4113')
    y=s.para(y,f"In a separate fit the star retains planet Ab, a second unknown planet is allowed around the star and C can host its own body. The direct comparison for adding a body to C gives a median factor of {math.exp(statistics.median(f(r,'ln') for r in z)):.3f}. The numerical path gap is larger than that departure from equal evidence.")
    y=s.note(y+13,'The visit likelihood replaces the original position whenever it is derived from the same exposures. Duplicate measurements do not enter these comparisons as independent observations.')

def tracks(s):
    u=lum()
    y=s.page('16   /   Resolved pairs','When Gaia measures both components',
        'With two absolute tracks, the location of a genuine astrometric signal is directly testable. Shared errors during the same scan and long gaps still matter.')
    y=s.section(y+17,'Königstuhl 1 B')
    y=s.para(y,'Thirty-five usable transits span 1,858 days with a large central gap. The long-period fit permits 10 to 8,000 days. A binary solution extends beyond that baseline, with a typical period of 2,830 days and a mass near 19 Jupiter masses. Long-term acceleration can give a similar arc.')
    rows=[['Astrometric models','Small / 0','Binary / 0','Score, small','Score, binary']]
    for key,desc in [('linear','Independent blocks'),('correlated','Add correlated errors'),('curvature','Add acceleration and jerk'),('all','All nine alternatives'),('only_curve','Cubic motion alone')]:
        a,b=[one('k1_average',option=key,hypothesis=name) for name in ('small','binary')]
        rows.append([desc,bf(f(a,'BF')),bf(f(b,'BF'))]+[f"{f(r,'cv'):+.2f}" for r in (a,b)])
    y=s.table(y+14,[173,73,73,89,92],rows,highlight=(4,),rh=19.9)
    y=s.caption(y,'Each side uses the same nuisance options with equal prior weights. The last two columns sum changes in log predictive density across four withheld intervals relative to the corresponding model with no added orbit. Training sets overlap.')
    y=s.para(y+12,'The binary predicts the omitted blocks better under the broad mixture. Its full-data evidence remains below one. A cubic trend can reproduce much of its predictive performance. Longer time coverage can distinguish a returning orbit from continued curvature.')
    y=s.section(y+16,'Luhman 16 as a two-brown-dwarf benchmark')
    extended=u['case']=='extended'
    lit='15 Hubble visits through 2022' if extended else '12 Hubble visits through 2016'
    y=s.para(y,f"This pair lets either brown dwarf host a smaller body. The orbit fit uses {u['n_A']} and {u['n_B']} accepted Gaia transits, {lit}, ground-based positions and eleven nights of differential velocities. We use a robust error model that allows correlated excursions [6].")
    g=[one('twin_intervals',case=u['case'],model=z,side=z) for z in 'AB']
    y=s.table(y+12,[172,74,81,83,91],[['Additional body','A / 0','B / 0','AB / A','Period (d)'],
        ['Broad search']+[digits(f(u,k),3) for k in ['BF_A0','BF_B0','BF_AB_A']]+['10–300']],rh=20)
    y=s.para(y+11,f"With log-uniform inner mass fractions from 0.001 to 0.10, the conditional 95th percentiles are {f(g[0],'m95'):.2f} and {f(g[1],'m95'):.2f} Jupiter masses for A and B. These are sensitive to the assumed prior. The tentative 28-, 46- and 214-day peaks do not survive as convincing joint evidence.")
    if extended:
        v=one('twin_predict',fit='extended',comparison='B0')
        e=one('twins/hst/by_method.csv',fit='shape')
        y=s.note(y+8,f"Remeasuring 24 earlier F814W exposures gave a visit RMS difference of {f(e,'visit_rms'):.2f} mas per coordinate. Three later visits from six more exposures change B / 0 by a factor of {f(v,'relative'):.3f}.")
    y=s.note(y+11,'SCR J1845−6357 and AL 189 illustrate two other limitations. A selected 72-day track can have an identifiable host without surviving a wide search. A two-year variation can be confused with slow astrometric errors.')


def inner_page(s):
    y=s.page('17   /   Gl 229 Ba and Bb','A mass difference inside Gl 229 B',
        'Gl 229 B is a known pair with a 12-day orbit. Here we test a third body orbiting both brown dwarfs. This is a different physical system from a moon orbiting a single object.')
    y=s.para(y+16,'A velocity difference measures the internal binary orbit and cancels any common velocity of the pair. We use both original velocities on each of seven nights, the measured interferometric closure phases and the outer-orbit data [7–9]. The pair mass and total mass must be linked in one model.')
    y=s.section(y+18,'How the pair mass changes with the data')
    t=y+12;xl=L+163;xr=RGT-68
    X=lambda u:xl+(u-65.)*(xr-xl)/8.
    bands=[]
    for k,lab in zip(['legacy_bary','dec_bary','all_bary'],['5 nights through Apr 2024','6 nights through Dec 2024','7 nights through Feb 2025']):
        z=one('gl_inner_dates',sample=k,kind='night_shared')
        bands.append((lab,[f(z,'M'+t+'_mid') for t in ('16','50','84')],ocean))
    for kind,lab in [('bluelab_shared','Shorter wavelengths'),('redlab_shared','Longer wavelengths'),('scale_shared','Scale free by ±1%')]:
        z=gj(kind)
        bands.append((lab,[f(z,'M'+t+'_mid') for t in ('16','50','84')],amber))
    z=one('tables/added_summary_42581.csv',model=0)
    bands.append(('Wide orbit only',[f(z,'MB'+t) for t in ('16','50','84')],ink))
    for tick in range(65,74):
        s.rule(X(tick),t-3,X(tick),t+152,line)
        s.txt(X(tick),t+165,tick,8.3,'Body',mid,'center')
    s.txt(RGT,t-4,'Median',8.1,'Strong',mid,'right')
    for i,(name,a,col) in enumerate(bands):
        py=t+i*21+9+(i//3)*5
        s.txt(L,py+3,name,9.6,'Body',ink)
        lo,v,hi=a
        s.rule(X(lo),py,X(hi),py,col,1.6)
        s.dot(X(v),py,3.4,col)
        for p in (lo,hi):s.rule(X(p),py-3,X(p),py+3,col,.8)
        s.txt(RGT,py+3,f'{v:.2f}',9.6,'Strong',col,'right')
    y=s.note(t+177,'Jupiter masses, median and 16th–84th percentiles. The teal series uses nested data sets and correlated phases within nights. Orange shows alternative fits of the seven nights. All six inner fits use 300 m/s common velocity uncertainty. The outer estimate is an initial single-system fit.')
    y=s.section(y+16,'An external check without using the outer mass twice')
    y=s.para(y,'Thompson et al. [8] obtained 70.0 [69.2, 70.9] Jupiter masses from the inner orbit with a broad mass prior. Their 71.0 estimate already uses the outer orbit. We compare with the former. Our earlier five-night fit gives a shorter period and lower mass. Differences in phase errors, data selection and time stamps matter.')
    data=[one('gl_refit_common',noise=k,kind='all',group='all')for k in ('shared0','shared300','half300')]
    y=s.call(y+15,'Periodic motion versus a mass difference with no extra orbit',
        f"The factors for orbital motion of the pair are {f(data[0],'BF_motion'):.2f} at zero common nightly velocity error and {f(data[1],'BF_motion'):.2f} at 300 m/s. Integrating a half-normal error prior with that scale gives {f(data[2],'BF_motion'):.2f}. These estimates carry numerical warnings. There is no robust independent orbital period.")
    y=s.note(y+11,'A direct test needs additional velocities of both components with a common reference, plus independent angular calibration. Stellar motion near 122 days must be checked separately against the annual observing window.')

def power_page(s):
    y=s.page('18   /   Observing programs','Which observations help most?',
        'These are blind simulations for specific masses and periods. Each includes another planet around the star. A correct recovery must also place the period within 10% of its input value.')
    y=s.section(y+18,'HD 206893 B at 0.4 Jupiter masses and 500 days')
    q=design('HD 206893',.4,500,12,50)
    y=s.para(y,'Twelve new visits in two seasons, with 50 µas per sky coordinate and 50 m/s per velocity. Each season has new zero points. The search is allowed to choose an incorrect period.')
    x0=L+95;x1=RGT-32
    X=lambda v:x0+(x1-x0)*v
    t=y+21
    for i in range(6):
        x=X(i/5)
        s.rule(x,t,x,t+121,line)
        s.txt(x,t+134,pct(i/5,0),8.6,'Body',mid,'center')
    for j,(name,key) in enumerate([('Sky only','sky_'),('Velocity only','velocity_'),('Both','')]):
        y0=t+j*41+7
        s.txt(L,y0+14,name,9.5,'Strong',ink)
        for i,(end,col) in enumerate([('detect','#7891A0'),('recover',ocean)]):
            v=f(q,key+end);u=y0+i*13
            s.rect(x0,u,X(v)-x0,10,col);s.txt(X(v)+5,u+8,pct(v),8.7,'Strong',col)
    s.rect(L+97,t+151,9,9,'#7891A0');s.txt(L+112,t+159,'Any detection',9.3,'Body',ink)
    s.rect(L+236,t+151,9,9,ocean);s.txt(L+251,t+159,'Detection with correct period',9.3,'Body',ink)
    y=s.para(t+174,'The velocity-only search flags more cases, including aliases. Combining both channels gives the most correct periods. The joint search has extra free coefficients and a separately calibrated detection threshold.')
    y=s.section(y+19,'Other designs under the same decision rule')
    plan=[('HD 206893',.4,500,16,30),('Gl 758',1,100,16,100),('HD 13724',1,171.4,16,50),('HD 4747',1,277.59,16,50)]
    rows=[['System','Mass','Days','Visits','Precision','Detected','Correct period']]
    for n,m,p,num,e in plan:
        r=design(n,m,p,num,e)
        rows.append([n,f'{m:g}',f'{p:g}',num,e,pct(f(r,'detect')),pct(f(r,'recover'))])
    y=s.table(y+2,[119,47,58,45,65,77,97],rows,rh=21)
    y=s.caption(y,'Visits span three seasons. Mass is in Jupiter masses. Precision has the same numerical value for µas per relative coordinate and m/s on B. Rates are for the joint search, using 1,024 injections for each design.')
    y=s.call(y+16,'How these tests were calibrated',
        'The search first checks the stellar data and propagates any fitted planet into the relative images. It then scans B over 10–1,000 days. Four simulated control populations calibrate a nominal 1% false-positive rate per target and design. The threshold applies to that search alone.')
    y=s.note(y+12,'These projections use a local approximation to the wide orbit. HD 206893 uses the annual-calibration model. HD 4747 excludes the original GRAVITY positions. The 624 designs are correlated. Allocation, cadence and achievable precision are open questions.')


def credits(s):
    y=s.page('37   /   Interpretation and sources','Reading the evidence',
        'A Bayes factor describes the data under two specified models. It becomes a probability for a companion only after specifying the prior odds and the alternatives being considered.')
    a,b,c=cd()
    y=s.section(y+18,'Prior sensitivity for CD−35 2722 B')
    rows=[['Reduction','Bayes factor','Prior 0.1%','Prior 1%','Prior 10%','Prior 50%']]
    for r in [a,b,c]:
        v=r['BF_mixed']
        rows.append([r['name'],bf(v)]+[pct(p*v/(1-p+p*v)) for p in [.001,.01,.1,.5]])
    v=one('cd_doppler',case='joint')
    u=f(v,'mixed')
    rows.append(['Coupled, 22 nights',odds(u)]+[pct(p*u/(1.-p+p*u),2 if p>.001 else 3)for p in [.001,.01,.1,.5]])
    y=s.table(y+2,[137,85,72,68,72,74],rows,rh=19)
    y=s.caption(y,'Numbers under each prior give the resulting conditional probability. These illustrative priors describe this target within a restricted set of hypotheses. The target was already selected for follow-up.')
    y=s.section(y+17,'Data and checks')
    y=s.para(y,'The accompanying analysis directory includes the reference grid, repeated fits, period and mass cells, numerical warnings and simulation controls. The interactive report works offline. The methods document describes the priors, measurement equations, exclusions and calibration alternatives. The SJTU π 2.0 ledger links all interrupted tasks to successful reruns.')
    y=s.note(y+11,'The public repository below contains the earlier study. The accompanying local analysis extends it. Alternative reductions and withheld subsets often use the same photons. No new telescope observations were taken.')
    y=s.section(y+18,'Selected references and data')
    refs=[
      ('Hoy et al. 2026','Published CD−35 2722 B signal','https://doi.org/10.1038/s41586-026-10751-w'),
      ('Hoy et al.','Public code and radial velocities','https://github.com/kevinmhoy/Nature_Hoy-2026'),
      ('Roberts et al. 2026','Relative astrometry and dynamical masses','https://arxiv.org/abs/2612.00740'),
      ('Gaia archive','Epoch astrometry data model','https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html'),
      ('Gaia-DR4 project','Brown dwarf companion analysis','https://github.com/phillippro/Gaia-DR4/tree/main/brown-dwarfs'),
      ('Bedin et al. 2024','HST astrometry of Luhman 16','https://arxiv.org/abs/2403.08865'),
      ('Xuan et al. 2024','Gl 229 B resolved as a binary','https://www.nature.com/articles/s41586-024-08064-x'),
      ('Thompson et al. 2025','Inner mass of Gl 229 B, Table 5 of the preprint','https://arxiv.org/abs/2502.05359'),
      ('Xuan et al.','Public interferometry and paired velocities','https://doi.org/10.5281/zenodo.13851639'),
      ('Kral et al.','HD 206893 B with VLTI/GRAVITY','https://arxiv.org/abs/2511.20091'),
      ('ESO archive','Raw GRAVITY and CRIRES+ observations','https://archive.eso.org/'),
      ('MAST','Calibrated Hubble exposures','https://mast.stsci.edu/')]
    for i,(name,label,url) in enumerate(refs):
        t=y+12+i*20.4
        s.txt(L,t,f'[{i+1}]',8.8,'Strong',mid)
        s.txt(L+32,t,name,9.25,'Strong',ink,bound=142)
        s.txt(L+183,t,label,9.25,'Body',ocean,bound=U-185,link=url)
        s.rule(L,t+6,RGT,t+6,line,.4)
    y=s.note(y+len(refs)*20.4+9,'Source titles in teal are clickable. SOURCES.md lists the data products and their provenance. REPRODUCTION.md covers execution and verification. Full numerical output is in results/.')

from supplement import line_page,double_page,alternatives

def build():
    target=ROOT/'REPORT.pdf'
    s=Sheet(target.with_suffix('.part.pdf'))
    for func in [cover,primary,transit_page,compression_page,discovery,profiles_page,test_page,line_page,double_page,cd_plan,
                 lambda s:print_group(s,True),lambda s:print_group(s,False),field_page,alternatives,limits_page,
                 tracks,inner_page,power_page,ep.wide_page,ep.recovered,ep.competing,ep.binaries,ep.star,
                 ep.both,ep.transit,ep.joint,ep.surface,cp.spectral,cp.position,cp.compare,mp.calendar,mp.peak,mp.limits,mp.epsilon,mp.examples,mp.velocities,credits]:func(s)
    s.save()
    if not s.notes:target.with_suffix('.part.pdf').replace(target)
if __name__=='__main__':build()
