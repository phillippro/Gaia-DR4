"""Create the research note and the paired outcome figure from the audited tables."""
import argparse
import json
import math
from pathlib import Path

import fitz
import numpy as np
import pandas as pd
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfgen.canvas import Canvas

from analyse import HERE, RESULTS, read_table
from mechanism import OBSERVED_DAYS, orbital_inputs

W,H=A4
L,R=42,W-42
SPAN=R-L
REG,BOLD,SERIF='Helvetica','Helvetica-Bold','Times-Bold'
INK,MUTED='#112D40','#496073'
BLUE,TEAL,RUST,GOLD,VIOLET='#275F9B','#006F67','#A63723','#985306','#633D81'
LINE,TINT,PALE,PEACH,WHITE='#CCD9DE','#F0F5F6','#E2F2EE','#FCECE6','#FFFFFF'
AGES=(100000,500000,1000000,2000000,5000000,10000000)
T=2_000_000
GROUPS=['main','tight','weak','full','rep']
NAMES=dict(main='Baseline',tight='Tighter IAS15',weak='Weaker planet tide',full='All-mass 1PN',rep='New draws')
REF={
 'Yang et al. (2025)':'https://doi.org/10.3847/1538-4357/add5f7',
 'Yang et al., Table 2':'https://arxiv.org/pdf/2505.07927#page=6',
 'Holman & Wiegert (1999)':'https://arxiv.org/pdf/astro-ph/9809315#page=6',
 'REBOUNDx forces':'https://reboundx.readthedocs.io/en/stable/effects.html',
 'Lund et al. (2014), §5':'https://arxiv.org/pdf/1407.7516#page=9',
 'NASA Exoplanet Archive':'https://exoplanetarchive.ipac.caltech.edu/cgi-bin/DisplayOverview/nph-DisplayOverview?objname=HAT-P-7+b',
 'Guillochon et al. (2011)':'https://doi.org/10.1088/0004-637X/732/2/74',
 'Core-dependent mass loss':'https://arxiv.org/abs/2605.14433',
 'REBOUND':'https://rebound.readthedocs.io/',
 'Keck Observatory Archive':'https://koa.ipac.caltech.edu/',
 'KPF pilot notes':'https://github.com/phillippro/Gaia-DR4/blob/main/hat-p-7/HAT-P-7c_KPF/START.md',
 'Tidal lag conventions':'https://arxiv.org/abs/1209.5724',
 'Yang et al., §4.3':'https://arxiv.org/pdf/2505.07927#page=12',
 'Original report, pp. 13-16':'https://github.com/phillippro/Gaia-DR4/blob/main/hat-p-7/hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf',
 'Figure code':'https://github.com/phillippro/Gaia-DR4/blob/main/hat-p-7/hat-p-7-cascade/batch/figures.py',
}


def one(x,**kw):
    for k,value in kw.items():
        x=x[x[k]==value]
    if len(x)!=1: raise ValueError((kw,len(x)))
    return x.iloc[0]


def fmt(p):
    if pd.isna(p): return 'open'
    if p==1: return '1'
    if p<.0001: return '<0.0001'
    return f'{p:.4f}'.rstrip('0').rstrip('.')


def interval(a,b,digits=2,sign=False):
    def part(x):
        return ('+' if x>0 and sign else '')+f'{x:.{digits}f}'
    return part(a) if a==b else part(a)+' to '+part(b)


def count(r,b):
    v=int(r.with_B if b else r.without)
    u=int(r.unknown1 if b else r.unknown0)
    return str(v) if not u else f'{v}-{v+u}'


def pair(r):
    return count(r,0)+' / '+count(r,1)


def years(t):
    return f'{t/1e6:g}'


def ref(t):
    return 'n/a' if pd.isna(t) or t<0 else f'{t/1000:,.1f}'


def fate(r):
    if r.HJ==1: return 'H'
    if r.disrupted==1: return 'D'
    if r.escaped==1: return 'E'
    return '.' if r.status=='active' else '?'


class Note:
    def __init__(self,folder,out,draft):
        self.folder=folder
        self.draft=draft
        self.out=out
        self.cache={}
        self.out.parent.mkdir(parents=True,exist_ok=True)
        self.pdf=Canvas(str(out),pagesize=A4,invariant=1,pageCompression=1)
        self.pdf.setTitle('HAT-P-7 | Perturbation, capture and survival')
        self.pdf.setAuthor('HAT-P-7 dynamics project')
        self.pdf.setSubject('Direct paired experiments with spin tides and relativistic precession')
        self.ic=orbital_inputs('main')
        self.p=0
        self.has_host=(folder/'host_states.tsv').exists()
        assert draft or self.has_host
        self.N=12+int(self.has_host)
        self.contents=[]
        self.fontboxes=[]
        self.audit=None if draft else json.loads((folder/'audit.json').read_text())

    def data(self,name):
        if name not in self.cache:
            self.cache[name]=read_table(self.folder/(name+'.tsv'))
        return self.cache[name]

    def metric(self,endpoint,group='main',age=T,subset='all',agree=False):
        key='agreement_contrasts' if agree else 'contrasts'
        return one(self.data(key),group=group,age=age,subset=subset,endpoint=endpoint)

    def text(self,x,y,s,size=10.,font=REG,color=INK,align='left',maxw=None):
        s=str(s)
        width=stringWidth(s,font,size)
        if maxw is not None and width>maxw+.1:
            raise ValueError(('line width',self.p,y,s,width,maxw))
        left=x-(width if align=='right' else width/2 if align=='center' else 0)
        if left<L-4 or left+width>R+4 or y<20 or y>H-15:
            raise ValueError(('page edge',self.p,x,y,s,width))
        self.pdf.setFont(font,size)
        self.pdf.setFillColor(HexColor(color))
        self.pdf.drawString(left,H-y,s)
        self.fontboxes.append((self.p,left,y-size*.75,left+width,y+size*.14,s))
        return width

    def para(self,y,s,size=10.55,leading=14.5,color=INK,x=L,width=SPAN,font=REG,bottom=None):
        lines=simpleSplit(s,font,size,width)
        for line in lines:
            self.text(x,y,line,size,font,color,maxw=width)
            y+=leading
        if y-leading>(bottom or 773):
            raise ValueError(('paragraph',self.p,lines[-1],y-leading,bottom))
        return y

    def box(self,x,y,w,h,color):
        self.pdf.setFillColor(HexColor(color))
        self.pdf.rect(x,H-y-h,w,h,stroke=0,fill=1)

    def line(self,x1,y1,x2,y2,color=LINE,width=.65):
        self.pdf.setStrokeColor(HexColor(color))
        self.pdf.setLineWidth(width)
        self.pdf.line(x1,H-y1,x2,H-y2)

    def circle(self,x,y,r,color):
        self.pdf.setFillColor(HexColor(color))
        self.pdf.circle(x,H-y,r,stroke=0,fill=1)

    def rule(self,y):
        self.line(L,y,R,y)

    def section(self,y,s):
        self.text(L,y,s,13,BOLD,maxw=SPAN)

    def link(self,x,y,name):
        size=9.1
        w=self.text(x,y,name,size,REG,BLUE)
        self.line(x,y+2,x+w,y+2,BLUE,.45)
        self.pdf.linkURL(REF[name],(x,H-y-3,x+w,H-y+size+1),relative=0,thickness=0)
        return x+w+18

    def refs(self,y,names):
        x=L
        for name in names: x=self.link(x,y,name)

    def header(self,tag,title):
        if self.p: self.pdf.showPage()
        self.p+=1
        anchor='p'+str(self.p)
        self.pdf.bookmarkPage(anchor)
        self.pdf.addOutlineEntry(title,anchor)
        self.text(L,37,'HAT-P-7    /    '+tag.upper(),9.1,BOLD,TEAL)
        self.text(R,37,'DRAFT' if self.draft else 'PAIRED ORBIT EXPERIMENTS     /     DEC 2026',8.6,REG,MUTED,'right')
        self.rule(49)
        self.text(L,84,title,24,SERIF,INK,maxw=SPAN)
        self.rule(789)
        self.text(L,808,'Gaia DR4     /     HAT-P-7     /     Direct integrations',8.9,REG,MUTED)
        self.text(R,808,f'{self.p:02d}     /     {self.N:02d}',9,BOLD,TEAL,'right')

    def table(self,y,headers,rows,positions,rowh=23,size=10,head=9.1,accent=()):
        # First column flush left, all other columns right-aligned.
        for n,row in enumerate([headers]+rows):
            if n in accent: self.box(L-3,y-rowh*.66,SPAN+6,rowh,PALE)
            assert len(positions)==len(row)
            for i,(x,word) in enumerate(zip(positions,row)):
                self.text(L+x,y,word,head if n==0 else size,BOLD if n==0 or n in accent else REG,
                          TEAL if not n else INK,'right' if i else 'left')
            self.rule(y+rowh*.34)
            y+=rowh
        return y

    def finish(self):
        assert self.p==self.N
        self.pdf.showPage()
        self.pdf.save()
        # Text bounding boxes exclude the top and bottom of the line leading.
        for i,(p,x,y,u,v,a) in enumerate(self.fontboxes):
            for q,l,t,r,b,s in self.fontboxes[i+1:]:
                if p!=q: break
                if min(u,r)-max(l,x)>.3 and min(v,b)-max(t,y)>.4:
                    raise ValueError(('text collision',p,a,s,(x,y,u,v),(l,t,r,b)))
        with fitz.open(self.out) as doc:
            assert len(doc)==self.N and len(doc.get_toc())==self.N
            assert sum(len(p.get_links()) for p in doc)>=10
            for p in doc:
                assert 'HAT-P-7' in p.get_text()
                if not self.draft:
                    assert 'DRAFT' not in p.get_text() and 'pending' not in p.get_text()
                p.get_pixmap(matrix=fitz.Matrix(1.4,1.4)).save(HERE/'tmp/pdfs'/f'page-{p.number+1}.png')
            # These pages are self-contained and double as repository figures.
            panels=[(1,'paired'),(3,'loss-history'),(self.N-2,'period-tilt')]
            if self.has_host:
                panels.append((6,'stellar-tide'))
            for page,name in panels:
                pic=doc[page].get_pixmap(matrix=fitz.Matrix(2.3,2.3),clip=fitz.Rect(32,59,W-32,782))
                pic.save((HERE/'tmp/pdfs' if self.draft else self.folder)/(name+'.png'))
        print(self.out,self.out.stat().st_size,'bytes')

    def overview(self):
        self.header('Principal result','B drives extreme orbits and more planet losses')
        e=self.metric('e90')
        lost=self.metric('loss')
        hot=self.metric('HJ')
        now=self.metric('HJ_at')
        joint=self.metric('HJ_at',agree=True)
        resolved_loss=self.metric('loss',agree=True)
        out=self.metric('c10',subset='qc0_gt10')
        self.para(116,'Adding the distant star B often drives companion c inward. Planet b then reaches '
            'extreme eccentricity and usually escapes or crosses a disruption boundary. The paired runs '
            'give no convincing evidence that B leaves more hot Jupiters at 2 million years (Myr).',
            12.,16.8,bottom=169)
        self.section(201,'What changed when B was added?')
        self.para(221,'The first four rows count events by 2 Myr. The last counts planets in a hot-Jupiter orbit at 2 Myr. '
            'Loss and survival include further integrations when both step sizes agree.',
            size=9.8,leading=13.5,color=MUTED,bottom=250)
        x0=L+173
        width=203
        self.text(L,268,'Baseline paired sample',9.3,BOLD,MUTED)
        for i,lab in enumerate(['Without B','With B']):
            self.text(R-65+65*i,268,lab,9.3,BOLD,BLUE if i==0 else RUST,'right')
        for frac in [0,.25,.5,.75,1.]:
            x=x0+width*frac
            self.text(x,268,f'{frac:.0%}',8.4,REG,MUTED,'center')
            self.line(x,277,x,490,LINE,.55)
        cases=[('Pericentre of c below 10 au',out),('Eccentricity of b above 0.9',e),
               ('b disrupted or escaped',resolved_loss),('First hot-Jupiter orbit',hot),('Hot Jupiter at 2 Myr',joint)]
        for k,(label,row) in enumerate(cases):
            y=295+k*44
            self.text(L,y+1,label,10.2,BOLD if k==4 else REG)
            self.text(L,y+13,f'{int(row.pairs)} paired configurations',8.6,REG,MUTED)
            for i,(col,v,u) in enumerate([(BLUE,row.without,row.unknown0),(RUST,row.with_B,row.unknown1)]):
                a=y-9+i*10
                s=width/row.pairs
                self.box(x0,a,v*s,7,col)
                if u: self.box(x0+v*s,a,u*s,7,'#9CBDE1' if i==0 else '#ECA28B')
                self.text(R-65+65*i,y+5,count(row,i),11.2,BOLD,col,'right')
        self.rule(500)
        self.para(516,'Only the first row requires c to start outside 10 au at pericentre. A hot Jupiter is bound to A '
            'with semimajor axis below 0.1 au and eccentricity below 0.1.',
            9.4,12.7,MUTED,bottom=540)
        self.section(565,'The losses differ more clearly than the captures')
        self.para(586,f'In {int(resolved_loss.only1)} pairs, b was lost only with B. In {int(resolved_loss.only0)}, it was lost '
            f'only without B. Adding B increased losses by {resolved_loss.delta_pp:.2f} percentage points '
            f'(95% draw bootstrap interval {interval(resolved_loss.lo95_pp,resolved_loss.hi95_pp,2,True)}, '
            f'paired p = {fmt(resolved_loss.p_flip)}). Before follow-up, IAS15 left {int(now.unknown0+now.unknown1)} states open. '
            f'Even then the loss increase was bounded by {interval(lost.min_delta_pp,lost.max_delta_pp,3,True)} points.',
            bottom=644)
        self.box(L,661,SPAN,83,PALE)
        self.text(L+12,682,'Primary test    /    Surviving hot Jupiters at 2 Myr',11.,BOLD,TEAL)
        self.para(701,f'Adding B changed the fraction by {joint.delta_pp:+.2f} points '
            f'(paired p = {fmt(joint.p_flip)}, 95% draw bootstrap interval {interval(joint.lo95_pp,joint.hi95_pp,2,True)}). '
            'IAS15 alone bounded the change at '
            f'{interval(now.min_delta_pp,now.max_delta_pp,2,True)} points. Those bounds reflect incomplete follow-up, '
            'before accounting for sampling uncertainty.',
            10.4,14,INK,L+12,SPAN-24,bottom=737)
        self.text(L,768,'Scope    24 exploratory KPF orbital draws  ×  4 phases  ×  2 branches. Conditional simulations only.',
                  9.5,REG,MUTED)

    def matrix(self):
        self.header('KPF baseline','HAT-P-7 outcomes in all 96 pairs by 2 Myr')
        self.para(111,'Each row holds four sets of initial phases for a single orbital draw. Read phases 0 to 3 from left '
            'to right in both blocks. A cell records first entry to a hot-Jupiter orbit or a loss. Entry has priority '
            'even if later survival is unknown.',10.4,14.2,bottom=145)
        z=self.data('outcomes')
        z=z[(z.group=='main')&(z.age==T)]
        ids=z.sort_values(['qc0','id'],ascending=[False,True]).id.unique()
        assert len(ids)==24
        xx=[L+133+i*27 for i in range(4)]+[L+259+i*27 for i in range(4)]
        cols=[L+12,L+62,L+100,np.mean(xx[:4]),np.mean(xx[4:]),L+407,L+478]
        for x,lab,sub in zip(cols,['Draw','q of c','B tilt','Without B','With B','c < 10','e > 0.9'],
                            ['ID','au','deg','0        1        2        3','0        1        2        3','with B','off / on']):
            self.text(x,167,lab,9.2,BOLD,TEAL,'center')
            if lab in ('Without B','With B'):
                for i,x2 in enumerate(xx[:4] if lab=='Without B' else xx[4:]):
                    self.text(x2,181,i,8.4,REG,MUTED,'center')
            else: self.text(x,181,sub,8.4,REG,MUTED,'center')
        self.rule(188)
        symbols={'E':(BLUE,WHITE),'D':(RUST,WHITE),'H':(TEAL,WHITE),'.':(TINT,MUTED),'?':(GOLD,WHITE)}
        for i,d in enumerate(ids):
            y=202+i*18.7+(8 if i>=13 else 0)
            rows=z[z.id==d].sort_values(['B','phase'])
            assert list(rows.phase)==[0,1,2,3]*2
            q=rows.qc0.iloc[0]
            if i==13: self.line(L,y-15,R,y-15,INK,1.)
            for x,s in zip(cols[:3],[d,f'{q:.2f}',f'{self.ic.iloc[rows.j.iloc[0]].IB:.0f}']):
                self.text(x,y,s,9.2,REG,INK,'center')
            for x,r in zip(xx,rows.itertuples()):
                token=fate(r)
                bg,fg=symbols[token]
                self.box(x-12,y-11.4,24,15.5,bg)
                if token=='.': self.circle(x,y-3.5,1.6,MUTED)
                else: self.text(x,y,token,9.2,BOLD,fg,'center')
            on=rows[rows.B==1]
            nc=on.c10.sum()
            self.text(cols[5],y,int(nc) if q>10 else 'n/a',9.4,BOLD if nc else REG,TEAL if nc else MUTED,'center')
            a,b=rows[rows.B==0].e90.sum(),on.e90.sum()
            self.text(cols[6],y,f'{a:.0f} / {b:.0f}',9.4,BOLD if b>a else REG,RUST if b>a else INK,'center')
        self.rule(654)
        for off,key,lab in [(0,'H','First entry'),(102,'D','Disruption'),(202,'E','Escape'),(291,'.','Active, no entry'),(426,'?','Unknown')]:
            if key=='?' and z.HJ.notna().all(): continue
            bg,fg=symbols[key]
            self.box(L+off,668,16,14,bg)
            if key=='.': self.circle(L+off+8,675,1.6,MUTED)
            else: self.text(L+off+8,678.5,key,9,BOLD,fg,'center')
            self.text(L+off+21,678.5,lab,9.2)
        self.para(705,'The divider separates the 13 draws with initial c pericentre above 10 au. The c column counts '
            'inward crossings among the four phases with B. Without B there were zero. The last column counts '
            'phases in which b exceeded eccentricity 0.9 while bound.',9.8,13.4,MUTED,bottom=739)
        self.para(762,'B tilt is its initial inclination to the planet plane. The four phases share the same orbit and enter '
            'the statistical test as a single draw. Source tables are outcomes.tsv and initial.tsv.',9.,12.,MUTED,bottom=778)

    def sequence(self):
        self.header('Mechanism','The inward motion of c comes first')
        z=self.metric('c10',subset='qc0_gt10')
        s=one(self.data('sequence'),group='main',age=T,B=1)
        self.para(114,f'In 52 pairs starting with the pericentre of c above 10 au, the orbit crossed that threshold '
            f'in {int(z.with_B)} branches with B and {int(z.without)} without it. The change was {z.delta_pp:.1f} percentage points '
            f'(95% draw bootstrap interval {z.lo95_pp:.1f} to {z.hi95_pp:.1f}, two-sided p = {fmt(z.p_flip)}). '
            'All four phases crossed in each of seven draws.',11.2,15.4,bottom=164)
        self.section(194,'The seven crossing draws with B')
        order=self.data('order')
        v=order[(order.group=='main')&(order.age==T)&(order.B==1)&order.t_c10.notna()]
        ids=v.groupby('id').t_c10.median().sort_values().index
        assert len(ids)==7 and len(v)==28 and v.t_loss.dropna().max()<1.e6
        for x,color,symbol,label in [(L,TEAL,0,'Pericentre of c below 10 au'),(L+155,GOLD,1,'Eccentricity of b above 0.9'),
                                    (L+310,RUST,2,'Loss of b')]:
            if symbol==1: self.box(x,207,5,5,color)
            elif symbol==2: self.line(x+2,206,x+2,214,color,1.8)
            else: self.circle(x+2,210,2.6,color)
            self.text(x+10,213,label,9,REG,MUTED)
        left,right=L+46,R-84
        scale=(right-left)/1.e6
        self.text(L,240,'Draw',9,BOLD,MUTED)
        self.text(R,240,'D / E',9,BOLD,MUTED,'right')
        for t in np.arange(0,1000001,200000):
            x=left+scale*t
            self.text(x,240,f'{t/1000:.0f}',8.8,REG,MUTED,'center')
            self.line(x,247,x,469)
        for k,d in enumerate(ids):
            rows=v[v.id==d].sort_values('phase')
            y=254+31*k
            self.text(L+8,y+11,d,10,BOLD)
            ne=rows.status.eq('escape').sum()
            nd=rows.status.str.startswith('disruption').sum()
            self.text(R,y+11,f'{nd} / {ne}',9.5,REG,INK,'right')
            for r in rows.itertuples():
                yi=y+5.4*r.phase
                xc=left+r.t_c10*scale
                if np.isfinite(r.t_e90):
                    xe=left+r.t_e90*scale
                    xl=left+r.t_loss*scale
                    self.line(xc,yi,xe,yi,'#729F9A',1.35)
                    self.line(xe,yi,xl,yi,'#DE9369',1.45)
                    self.box(xe-1.9,yi-1.9,3.8,3.8,GOLD)
                    self.line(xl,yi-2.3,xl,yi+2.3,RUST,1.5)
                self.circle(xc,yi,2.05,TEAL)
            if not (ne+nd):
                self.text(left+scale*300000,y+11,'No extreme eccentricity by 2 Myr',9,REG,MUTED)
        self.rule(470)
        self.para(487,'Time since initialization in thousands of years. Within a draw, phases 0 to 3 run from top to bottom. '
            'D and E count disruptions and escapes. Closely spaced markers can coincide at this scale.',
            9.35,12.7,MUTED,bottom=511)
        self.para(531,f'In {int(s.c_then_e90)} cases, b subsequently exceeded eccentricity 0.9. All were lost, with '
            f'{int(s.disrupted)} disruptions and {int(s.escaped)} escapes. The median interval from that eccentricity crossing '
            f'to loss was {s.median_to_loss_yr:,.0f} years. Even the earlier rise past 0.4 followed c by at least '
            f'{s.min_lead_yr:,.0f} years.',bottom=576)
        self.section(604,'Two controls separate the companions’ roles')
        if (self.folder/'control_contrasts.tsv').exists():
            p=one(self.data('control_contrasts'),age=T,start_gt_au=10)
            match=one(self.data('control_agreement'),group='main',B=1,age=T)
            desc=(f'When one point mass replaced A and b, c crossed below 10 au in {int(p.with_B)} of 52 runs '
                  f'with B and {int(p.without)} without B. This includes all {int(match.both)} baseline crossings. '
                  'B can drive c inward even without feedback from the planet.')
        else:
            assert self.draft
            desc='Point-mass control pending.'
        self.para(626,desc,bottom=662)
        if (self.folder/'no_c_contrasts.tsv').exists():
            u=one(self.data('no_c_contrasts'),age=T,endpoint='e40')
            desc=(f'When we removed c and kept B’s initial orbital elements, b’s maximum eccentricity '
                  f'was {u.max_e1:.6f} across 52 runs with B. The direct effect of B alone was weak over '
                  '2 Myr. Slower forcing remains possible.')
        else:
            assert self.draft
            desc='Control without c pending.'
        self.para(686,desc,bottom=726)
        w=one(self.data('approach_contrasts'),group='main',age=T)
        self.para(751,f'Of the 24 extreme orbits, {int(w.ordered_q03_1)} had an instantaneous pericentre below 0.03 au. '
            f'Only {int(w.ordered_d03_1)} reached a measured separation that small. An instantaneous orbit can change before the predicted approach.',
            9.45,13.,MUTED,bottom=774)

    def loss_curves(self):
        self.header('Timing of physical losses','Where did the extra losses occur?')
        self.para(115,'When c started outside 10 au at pericentre, losses accumulated mainly with B. '
            'When c started closer in, b was often lost early on both sides. The same pattern appeared '
            'in a new sample with one phase per draw.',11.2,15.4,bottom=161)
        x1,x2=L+30,L+SPAN/2+39
        width=SPAN/2-49
        height=113.
        data=self.data('loss_history')
        for x,color,label,dash in [(L,BLUE,'Without B',True),(L+101,RUST,'With B',False)]:
            if dash: self.pdf.setDash(4,2)
            self.line(x,181,x+20,181,color,1.6)
            self.pdf.setDash()
            self.text(x+25,184,label,9.25,REG,INK)
        self.box(L+193,175,14,9,'#C0D2EB')
        self.box(L+208,175,14,9,'#F4C3B6')
        self.text(L+228,184,'Possible additional losses after follow-up stopped',9.25,REG,INK)
        self.rule(196)
        for x,title in [(x1,'Initial pericentre of c above 10 au'),(x2,'Initial pericentre of c at or below 10 au')]:
            self.text(x+width/2,218,title,10.4,BOLD,TEAL,'center')
        for g,title,top in [('main','Baseline',260),('rep','New draws',460)]:
            self.text(L,top-16,title,10.6,BOLD,INK)
            for xp,s in [(x1,'qc0_gt10'),(x2,'qc0_le10')]:
                m=self.metric('loss',g,subset=s)
                self.text(xp+width,top-16,f'{int(m.pairs)} pairs',9.2,REG,MUTED,'right')
                def X(t):
                    return xp+width*math.log(t/1000)/math.log(T/1000)
                def Y(v):
                    return top+height*(1.-v)
                for frac in [0,.25,.50,.75,1.]:
                    y=Y(frac)
                    self.text(xp-5,y+2.8,f'{frac:.0%}',8.4,REG,MUTED,'right')
                    self.line(xp,y,xp+width,y,LINE,.5)
                for t,lab in [(1000,'1k'),(10000,'10k'),(100000,'100k'),(1000000,'1M'),(T,'2M')]:
                    self.line(X(t),Y(0)+2,X(t),Y(0)+5,LINE,.85)
                    self.text(X(t),Y(0)+15,lab,8.6,REG,MUTED,'center')
                curves=[]
                for side,color,fill in [(1,RUST,'#F4C3B6'),(0,BLUE,'#C0D2EB')]:
                    z=data[(data.group==g)&(data.subset==s)&(data.B==side)&(data.yr>=1000)]
                    assert z.yr.iloc[0]==1000 and z.yr.iloc[-1]==T and z.yr.is_monotonic_increasing
                    end=z.iloc[-1]
                    assert end.loss==(m.with_B if side else m.without)
                    assert end.open_after==(m.unknown1 if side else m.unknown0)
                    path=self.pdf.beginPath()
                    path.moveTo(xp,H-Y(z.lower.iloc[0]))
                    for a,b in zip(z.itertuples(),z.iloc[1:].itertuples()):
                        if a.open_after:
                            self.box(X(a.yr),Y(a.upper_after),X(b.yr)-X(a.yr),Y(a.lower)-Y(a.upper_after),fill)
                        path.lineTo(X(b.yr),H-Y(a.lower))
                        path.lineTo(X(b.yr),H-Y(b.lower))
                    curves.append((path,color,side))
                for path,color,side in curves:
                    if not side: self.pdf.setDash(3.2,2.)
                    self.pdf.setStrokeColor(HexColor(color))
                    self.pdf.setLineWidth(1.35)
                    self.pdf.drawPath(path,stroke=1,fill=0)
                    self.pdf.setDash()
                self.text(xp,top+height+32,'Losses by 2 Myr',9.2,REG,MUTED)
                self.text(xp+width,top+height+32,pair(m),10.2,BOLD,INK,'right')
        self.rule(617)
        self.para(634,'Lines give cumulative disruptions and escapes as a share of all initial configurations on each side. '
            'Time in years uses a logarithmic scale from 1,000 to 2 million. The first point includes any earlier loss. '
            'Counts read without B / with B. Ranges show missing outcomes in direct IAS15.',9.55,13.2,MUTED,bottom=674)
        u=self.metric('loss',subset='qc0_gt10')
        v=self.metric('loss',subset='qc0_le10')
        rep=self.metric('loss','rep',subset='qc0_gt10')
        self.section(702,'The initially wider orbits account for most of the difference')
        self.para(722,f'By 2 Myr, B increased the baseline loss fraction by {u.delta_pp:.1f} percentage points '
            f'for the wider orbits. For the closer orbits, the difference ranged from '
            f'{interval(v.min_delta_pp,v.max_delta_pp,1,True)} points. In the new sample, the wider orbits '
            f'showed an increase of {interval(rep.min_delta_pp,rep.max_delta_pp,1)} points. '
            'These are conditional comparisons at the assumed starting distance of b.',bottom=774)

    def sensitivity(self):
        self.header('Robustness','Excitation repeats more reliably than capture')
        self.para(114,'Four calculations use the same initial pairs, changing one assumption at a time. A fifth '
            'samples new orbits from the same exploratory KPF distribution. No trajectory or phase is '
            'counted as a new independent observation when an integration is repeated.',11.2,15.4,bottom=164)
        self.section(190,'Outcomes by 2 Myr, without B / with B')
        self.text(L,210,'Each side has 96 branches. The p column compares hot-Jupiter occupancy at 2 Myr.',9.7,REG,MUTED)
        rows=[]
        for g in GROUPS:
            e,h,r=[self.metric(k,g) for k in ('e90','HJ','retro_first')]
            loss,hot=[self.metric(k,g,agree=True) for k in ('loss','HJ_at')]
            rows.append([NAMES[g],pair(e),pair(loss),pair(h),pair(r),pair(hot),fmt(hot.p_flip)])
        self.table(237,['Calculation','e > 0.9','Loss','Entry','Retro entry','At 2 Myr','p'],rows,[0,166,228,291,368,438,SPAN],
                   rowh=23,accent=(1,))
        self.para(385,'Loss and occupancy include follow-up where both step sizes agree. A retrograde entry requires '
            'an angle above 90° between the orbital angular momentum of b and the stellar spin at first entry.',
            9.5,13,MUTED,bottom=407)
        w=self.data('agreement')
        w=w[(w.other=='tight')&(w.age==T)]
        cap=w[w.endpoint=='HJ']
        c=w[w.endpoint=='c10']
        self.section(435,'The close encounters are sensitive to small changes')
        assert c.main_only.sum()+c.other_only.sum()==cap.both_yes.sum()==0
        timing=self.data('setting_patterns')
        same=timing[(timing.age==T)&(timing.B==1)&timing.precision_e90_span_yr.notna()]
        self.para(456,f'Tightening the IAS15 tolerance from 1e-8 to 1e-10 left all {int(c.compared.sum())} crossing '
            f'classifications unchanged. In {len(same)} branches with B, c crossed 10 au and b later exceeded '
            f'eccentricity 0.9 at both tolerances. The median absolute shifts in the two event times were '
            f'{same.precision_c10_span_yr.median():.2f} years and {same.precision_e90_span_yr.median():,.0f} years, '
            f'respectively. None of the {int(cap.compared.sum())} comparable branches entered a hot-Jupiter orbit '
            'at both tolerances.',bottom=507)
        weak=self.metric('HJ','weak')
        def repeated(k):
            return one(self.data('setting_counts'),age=T,B=1,subset='qc0_gt10',endpoint=k)
        a,b,c=repeated('c10'),repeated('c_before_e90'),repeated('q03')
        assert not weak.without+weak.with_B+weak.unknown0+weak.unknown1
        self.para(530,f'Across all four settings, the same {int(a.all_yes)} branches with B crossed 10 au. '
            f'In {int(b.all_yes)}, b then exceeded eccentricity 0.9 in every setting. Only {int(c.all_yes)} reached a '
            'pericentre below 0.03 au every time. Reducing the planet lag 100-fold gave no entries.',
            bottom=568)
        self.section(591,'A second sample probes the small number of distinct orbits')
        rep=self.metric('c10','rep',subset='qc0_gt10')
        rep_seq=one(self.data('sequence'),group='rep',age=T,B=1)
        limit=one(self.data('incidence'),group='rep',B=1,mode='direct',endpoint='retro_first')
        assert limit.yes==limit.unknown==0 and limit.draws==96
        self.para(612,f'In {int(rep.pairs)} initially exterior pairs, c crossed 10 au in {int(rep.with_B)} cases with B '
            f'and {int(rep.without)} without. With B, b then passed eccentricity 0.9 in {int(rep_seq.c_then_e90)} cases. '
            f'IAS15 recorded {int(rep_seq.c_then_e90_then_loss)} subsequent losses. All three entries were prograde '
            f'and had B. Zero retrograde entries in 96 draws with B gives a one-sided 95% upper limit of '
            f'{limit.upper95:.2%} per single-phase draw under this model.',bottom=672)
        stable=self.data('stability_agreement')
        st,repst=[one(stable,group=g,age=T,subset='passes',endpoint='loss') for g in ('main','rep')]
        for g in ('main','rep'):
            assert pair(one(stable,group=g,age=T,subset='passes',endpoint='HJ_at'))=='0 / 0'
        tight=one(stable,group='tight',age=T,subset='passes',endpoint='HJ_at')
        self.para(689,f'Among pairs passing an initial stability check at 3 au, losses were {pair(st)} of {int(st.pairs)} '
            f'in the baseline and {pair(repst)} of {int(repst.pairs)} in the new sample. Neither retained a hot Jupiter '
            f'in this subset at 2 Myr. At tighter tolerance, {int(tight.with_B)} survived with B. '
            'This exploratory screen uses an empirical test-particle fit.',
            bottom=743)
        self.refs(765,['Holman & Wiegert (1999)','Yang et al. (2025)','REBOUNDx forces'])

    def retro(self):
        self.header('Draw 65   /   phase 2','One retrograde entry changes fate on refinement')
        z=self.data('captures')
        r=one(z,group='full',j=125)
        if (self.folder/'draw65.tsv').exists():
            all65=self.data('draw65')
            x=all65[all65.j==125].sort_values('eps',ascending=False)
        else:
            assert self.draft
            temp=[]
            for g in ['full','retro9','retro10','retro11','retro12']:
                d=read_table(self.folder/(g+'_snapshots.tsv.gz'))
                temp.append(one(d,j=125,snapshot='latest'))
            x=pd.DataFrame(temp).reset_index(drop=True)
        assert len(x)==5 and (x.psi_first>90).sum()==1
        self.para(115,f'In the all-mass relativistic run, branch 125 reached a hot-Jupiter orbit at '
            f'{r.t_HJ/1000:.1f} thousand years with a true spin-orbit angle of {r.psi_first:.1f}°. '
            'The same initial configuration without B stayed outside the hot-Jupiter criterion. '
            'This was the only retrograde entry by 2 Myr in the five ensembles.',11.1,15.5,bottom=167)
        self.section(195,'Repeat the same four bodies from time zero')
        self.para(215,'Time since initialization in thousands of years. Only the IAS15 accuracy setting changes. '
            'The last column gives the first hot-Jupiter state or the earlier absorbing event.',
            9.6,13.3,MUTED,bottom=235)
        rows=[]
        for v in x.itertuples():
            if v.t_HJ>=0:
                status=('Retrograde' if v.psi_first>90 else 'Prograde')+f' ({v.psi_first:.1f}°)'
            else:
                status={'disruption_A':'Disrupted by A','escape':'Escape'}[v.state]
            rows.append([f'1e{int(round(math.log10(v.eps)))}',f'{v.t_c10/1000:.5f}',ref(v.t_e90),
                         ref(v.t_HJ if v.t_HJ>=0 else v.yr),status])
        self.table(260,['Epsilon','c below 10 au','b above e = 0.9','Event time','Outcome'],
                   rows,[0,152,269,356,SPAN],24,10.3,9.1,(1,))
        delta=x.t_c10.max()-x.t_c10.min()
        self.para(417,f'The first inward crossings of c span only {delta:.2f} years. The rise in b’s '
            f'eccentricity past 0.9 spans {(x.t_e90.max()-x.t_e90.min())/1000:.1f} thousand years. '
            'The four tighter trials produced one prograde entry, two disruptions and one escape. '
            'They probe sensitivity of one realization and add no independent orbital draws.',bottom=468)
        self.section(490,'What changes if the stellar tide is weaker from the start?')
        if (self.folder/'start_comparison.tsv').exists():
            local=self.data('start_comparison')
            local=local[local.build=='local']
            assert len(local)==8 and not local[local.j==124].entry.sum()
            assert one(local,j=125,QA=1.e7,eps=1.e-8).retro_entry==1
            assert one(local,j=125,QA=1.e7,eps=1.e-10).state=='disruption_A'
            loose=one(local,j=125,QA=1.e8,eps=1.e-8)
            tight=one(local,j=125,QA=1.e8,eps=1.e-10)
            assert loose.state=='disruption_A' and tight.state=='escape'
            self.para(511,'A second build reproduced the retrograde entry at 1e-8 and disruption at 1e-10. '
                'Reducing only the lag of star A tenfold from time zero led to disruption at '
                f'{loose.observed_yr/1000:.1f} kyr (1e-8) or escape at {tight.observed_yr/1000:.1f} kyr (1e-10). '
                'Neither weaker-tide run formed a hot Jupiter. Without B, none of the four runs did.',
                10.5,14.,bottom=558)
            self.para(580,'These eight tests revisit one selected pair. A change in its fate does not establish a change in a rate.',
                      9.4,12.5,MUTED,bottom=595)
        else:
            assert self.draft
            self.para(511,'Tests from time zero pending.',bottom=565)
        self.box(L,604,SPAN,102,PEACH)
        self.text(L+12,626,'A narrow margin above disruption',11.2,BOLD,RUST)
        self.para(646,f'The closest sampled separation before entry was {r.dmin:.5f} au, just '
            f'{100*(r.d_over_rdis-1):.2f}% above the assumed disruption radius. Raising its multiplier from '
            f'2.00 to 2.05 would have removed this trajectory before capture. '
            'The angle and the survival of this individual orbit both depend on the model.',
            10.4,14.,INK,L+12,SPAN-24,bottom=698)
        a=self.data('agreement_outcomes')
        end=one(a,group='full',j=125,age=T)
        if end.loss==1:
            lost=one(self.data('survivors'),group='full',j=125,age=T)
            assert lost.source_16==lost.source_32=='split_then_disruption_A'
            assert one(a,group='full',j=125,age=1_000_000).retro_at==1
            s=(f'Both continuations were retrograde at 1 Myr. After returning to IAS15, both crossed '
               f'A’s disruption boundary at {lost.loss_yr_32/1.e6:.3f} Myr, only {lost.loss_gap_yr:.1f} years apart.')
        elif end.HJ_at==1:
            s='Both post-capture resolutions retained a hot Jupiter at 2 Myr.'
        elif end.HJ_at==0:
            s='Both post-capture resolutions put b outside the hot-Jupiter criterion at 2 Myr.'
        else:
            s='The paired continuations do not establish the state of this candidate at 2 Myr.'
        self.para(733,s+' This comparison starts from the same saved orbit. Its formation remains uncertain.',
                  10.2,14,INK,bottom=772)

    def stellar_tide(self):
        self.header('After capture   /   branch 125','Does a weaker stellar tide change survival?')
        states=self.data('host_states')
        checks=self.data('host_check')
        rates=self.data('host_decay')
        assert len(checks)==8 and checks.passes.eq(1).all()
        assert rates.complete.eq(1).all() and (rates.max_sampled_e<.001).all()
        anchor=np.fromstring((self.folder/'anchors/full_125_check.txt').read_text(),sep=' ')
        start,first=anchor[2],anchor[7]
        base=one(states,model='original',age=T,resolution=32)
        alt=one(states,model='weak_host',age=T,resolution=32)
        assert base.outcome=='loss' and alt.outcome=='hot'
        assert states[states.model=='weak_host'].outcome.eq('hot').all()
        self.para(115,f'We restarted the same retrograde orbit at {start:,.0f} years, {start-first:.0f} years after entry. '
            f'Only the time lag of star A changed, from {base.tau_A_s:.3f} to {alt.tau_A_s:.3f} seconds. '
            'Both calculations kept the planet’s lag, the other two stars, the positions, velocities and '
            'spin vectors. The spins then evolved with the orbits.',11.,15.4,bottom=166)
        self.section(192,'Planetary period after the common starting point')
        self.text(L,212,'Period in days',9.5,BOLD,MUTED)
        x0,x1=L+30,R-6
        X=lambda t:x0+(x1-x0)*(t/1.e6-.65)/1.35
        Y=lambda p:394.-(p-.4)*150.
        def days(a): return math.tau*365.25/anchor[4]*(a/3.)**1.5
        for p in [.5,.75,1.,1.25,1.5]:
            self.line(x0,Y(p),x1,Y(p))
            self.text(x0-7,Y(p)+3,f'{p:.2f}',9.,REG,MUTED,'right')
        for t in [.75,1.,1.25,1.5,1.75,2.]:
            x=X(t*1.e6)
            self.line(x,394,x,398)
            self.text(x,410,f'{t:.2f}',9.,REG,MUTED,'center')
        self.line(x0,394,x1,394)
        self.text((x0+x1)/2,428,'Time from initialization (Myr)',9.7,BOLD,MUTED,'center')
        saved=read_table(self.folder/'continuations.tsv.gz')
        orig=saved[(saved.group=='full')&(saved.j==125)&(saved.resolution==32)]
        hist=one(self.data('continuation_history'),group='full',j=125,resolution=32)
        weak=read_table(self.folder/'host32.tsv.gz')
        assert orig.yr.iloc[0]==weak.yr.iloc[0]==start
        for data,color in [(weak,TEAL),(orig,RUST)]:
            coords=[(X(v.yr),Y(days(v.a))) for v in data.itertuples()]
            assert all(x0<=x<=x1 and 229<=y<=394 for x,y in coords)
            if color==RUST:
                assert hist.last_state=='disruption_A'
                coords.append((X(hist.last_yr),Y(days(hist.last_a))))
            path=self.pdf.beginPath()
            path.moveTo(coords[0][0],H-coords[0][1])
            for x,y in coords[1:]:
                path.lineTo(x,H-y)
            self.pdf.setStrokeColor(HexColor(color))
            self.pdf.setLineWidth(1.9)
            self.pdf.drawPath(path,stroke=1,fill=0)
            self.circle(*coords[-1],3.2,color)
        self.circle(X(start),Y(days(orig.a.iloc[0])),3.3,INK)
        self.text(X(1.50e6),243,'One tenth of the stellar lag',10.2,BOLD,TEAL)
        self.text(X(.78e6),286,'Original lag',10.2,BOLD,RUST)
        self.text(X(hist.last_yr)+10,Y(days(hist.last_a))-11,
                  f'Disruption at {base.loss_yr/1.e6:.3f} Myr',10.,BOLD,RUST)
        self.para(451,'Lines join the saved states at the finer resolution. The original run switches back to IAS15 '
            'for the final close approach. Periods are instantaneous two-body estimates. Both runs begin '
            f'below the observed {OBSERVED_DAYS:.3f} days.',9.45,13.,MUTED,bottom=480)
        self.section(508,'Period and true obliquity at the same ages')
        rows=[]
        for name,label in [('original','Original'),('weak_host','One tenth')]:
            for n in (16,32):
                row=[label,str(n)]
                for age in [1_000_000,T]:
                    v=one(states,model=name,resolution=n,age=age)
                    row+=([f'{v.period_d:.5f}',f'{v.psi_deg:.3f}°'] if v.outcome=='hot' else ['Lost','–'])
                rows.append(row)
        self.table(532,['Stellar lag','Steps / orbit','Days at 1 Myr','Tilt at 1 Myr','Days at 2 Myr','Tilt at 2 Myr'],
                   rows,[0,141,240,328,427,SPAN],rowh=21,size=10.,head=9.,accent=(3,4))
        gap=checks.d_psi.max()
        self.para(648,f'At 1, 5 and 10 thousand years after entry, both weaker-tide solutions agreed with a separate '
            f'IAS15 run to within {math.ceil(gap*10000)/10000:.4f}° in tilt. Over the next {rates.interval_yr.min()/1.e3:.0f} thousand '
            'years, the measured orbital decay agreed with the circular stellar-tide prediction to within '
            f'{math.ceil(10000*(rates.ratio-1.).abs().max())/100:.2f}%.',10.15,14.,bottom=695)
        self.box(L,710,SPAN,65,PALE)
        both=states[(states.model=='weak_host')&(states.age==T)]
        label='retrograde' if both.psi_deg.gt(90).all() else 'inside the hot-Jupiter criterion'
        self.para(731,f'The weaker tide leaves this orbit {label} at 2 Myr. The period is still '
            f'{100*(1.-alt.period_d/OBSERVED_DAYS):.1f}% shorter than observed. '
            'This test begins after capture. It cannot establish how likely the orbit was to form or '
            'which time lag describes HAT-P-7 A.',
            10.4,14.,INK,L+12,SPAN-24,bottom=767)

    def residence(self):
        self.header('First entry and survival','How long did the compact orbits last?')
        h=self.metric('HJ')
        c=self.data('captures')
        orig=c[(c.group=='main')&(c.t_HJ<=T)].sort_values('j')
        self.para(115,f'By 2 Myr the baseline produced {count(h,0)} first entries without B and {count(h,1)} with B. '
            'All started with c already inside 10 au at pericentre. After entry we tested a split integrator '
            'at 16 and 32 steps per orbit, with smaller steps for eccentric orbits. Close approaches return to IAS15.',
            11.,15.3,bottom=167)
        assert (orig.qc0<=10).all()
        self.section(191,'Baseline candidates at first attainment')
        rows=[]
        for v in orig.itertuples():
            rows.append([str(v.j),f'{v.id}.{v.phase}',('Yes' if v.B else 'No'),f'{v.qc0:.2f}',
                         f'{v.t_HJ/1.e6:.3f}',f'{v.period_first_d:.3f}',f'{v.psi_first:.1f}°',f'{v.eta_limit:.3f}'])
        self.table(216,['Branch','Draw.phase','B','Initial q of c','Myr','Days','Tilt','Limit'],
                   rows,[0,105,148,234,300,375,444,SPAN],rowh=22)
        self.para(331,'Lengths are in au. The final column gives the largest disruption multiplier allowed by the '
            'sampled separations through entry. The adopted value is 2.00 times the planet radius scaled by '
            'the cube root of the star-to-planet mass ratio.',9.5,12.8,MUTED,bottom=365)
        a=self.data('agreement_outcomes')
        self.section(391,'State at each age after checking both continuations')
        def status(j,t):
            v=a[(a.group=='main')&(a.j==j)&(a.age==t)]
            if not len(v): return 'Open'
            v=v.iloc[0]
            if v.loss==1: return 'Lost'
            if v.HJ_at==1: return 'Retrograde' if v.retro_at==1 else 'Prograde' if v.retro_at==0 else 'Hot Jupiter'
            if v.HJ_at==0: return 'Other'
            return 'Open'
        rows=[[str(v.j),f'{v.current_yr:,.1f}']+[status(v.j,t) for t in AGES[2:]] for v in orig.itertuples()]
        self.table(417,['Branch','IAS15 stretch (yr)','1 Myr','2 Myr','5 Myr','10 Myr'],
                   rows,[0,154,242,332,422,SPAN],rowh=22,size=10.1)
        pairs=self.data('pairs_2myr')
        baseline=pairs[pairs.group=='main']
        other=[v for b in (0,1) for v in baseline.loc[
            baseline[f'outcome_{b}'].str.startswith('hot_'),f'outcome_{1-b}']]
        assert other==['disruption_A']*3
        self.para(532,'Stretch is the final uninterrupted time inside the criterion at the IAS15 pause. '
            'Other means outside the criterion. For all three hot Jupiters present at 2 Myr, the planet '
            'in the opposite branch was disrupted by A.',
            9.5,12.8,MUTED,bottom=565)
        self.section(593,'How much does the disruption prescription matter?')
        threshold=self.data('disruption_sensitivity')
        alt=one(threshold,group='main',age=T,eta=2.2,endpoint='HJ')
        all_hi=threshold[(threshold.age==T)&(threshold.endpoint=='HJ')&(threshold.eta==2.7)]
        assert len(all_hi)==5 and all_hi[['without','with_B','unknown0','unknown1']].sum().sum()==0
        self.para(616,f'At a multiplier of 2.20, first entries drop to {pair(alt)} without / with B. At 2.70, '
            'none of the entries in any of the five samples survive the stricter cut. This check moves the '
            'absorbing radius outward while leaving the preceding forces unchanged. It cannot predict '
            'the outcome of partial mass loss or a smaller radius.',bottom=671)
        scale=self.data('decay_check')
        v=scale[(scale.overlap_passed==1)&(scale.complete==1)&(scale.max_sampled_e<=.001)]
        error=(100*(v.ratio-1)).abs().max()
        self.para(690,f'Even circular orbits can shrink as tides transfer angular momentum to the star. '
            f'In {len(v)} nearly circular intervals of at least 100 kyr, the measured decrease in a to the eighth '
            f'power agreed with the stellar-tide prediction to within {math.ceil(error*100)/100:.2f}%. '
            'The stellar time lag remains an assumption.',bottom=739)
        self.refs(764,['Guillochon et al. (2011)','Core-dependent mass loss','Yang et al., §4.3'])

    def late(self):
        self.header('Time dependence','A temporary flip is different from migration')
        f=one(self.data('tilt_summary'),group='main',age=T,B=1,subset='qc0_gt10')
        self.para(115,f'In the initially exterior sample, b’s spin-orbit angle crossed 90° with B in '
            f'{int(f.flip)} of {int(f.n)} cases by 2 Myr. Of those planets, {int(f.flipped_and_loss)} were lost. '
            f'The other {int(f.flipped_and_active)} were on wide, prograde orbits at 2 Myr. '
            'None was a retrograde hot Jupiter.',11.2,15.4,bottom=166)
        self.section(193,'The four surviving tilt excursions all belong to draw 67')
        v=self.data('tilts')
        w=v[(v.group=='main')&(v.age==T)&(v.qc0>10)&(v.B==1)&(v.status=='active')]
        assert set(w.id)=={67} and w.retrograde_at_age.eq(0).all()
        rows=[[str(r.phase),f'{r.t_flip/1000:.1f}',f'{r.a_flip:.3f}',f'{r.mutual_flip:.1f}°',
               f'{r.a_at:.3f}',f'{r.psi_at:.1f}°'] for r in w.itertuples()]
        self.table(219,['Phase','Tilt past 90° (kyr)','a at flip','b-c angle','a at 2 Myr','Tilt at 2 Myr'],
                   rows,[0,146,229,317,410,SPAN],rowh=22)
        self.para(338,'The planet remained near 3 au. At the flip, the b and c orbit normals were separated by '
            'only about 11°. Their mutual angle and the angle to the stellar spin measure different things.',
            9.6,13.,MUTED,bottom=369)
        self.section(397,'Follow-up of all 96 baseline pairs')
        self.text(L,417,'Without B / with B. Counts use the original denominators at every age.',9.7,REG,MUTED)
        rows=[]
        for t in AGES:
            if t not in self.data('outcomes').age.values: continue
            crossing=self.metric('c10',age=t,subset='qc0_gt10')
            direct=self.metric('HJ_at',age=t)
            agreed=self.metric('HJ_at',age=t,agree=True)
            loss=self.metric('loss',age=t,agree=True)
            rows.append([years(t),pair(crossing),pair(self.metric('HJ',age=t)),pair(direct),
                         pair(agreed),pair(loss)])
        self.table(445,['Myr','c < 10 au','First entry','HJ, direct','HJ, combined','Loss, combined'],
                   rows,[0,102,194,294,397,SPAN],21.7,9.9,9.1,(4,))
        self.para(614,'The crossing column uses the 52 initially exterior pairs. First entry is cumulative. '
            'The two HJ columns count hot Jupiters at the stated age. The combined estimate adds only '
            'validated extensions that agree at both resolutions. Ranges show unobserved cases.',
            9.65,13.2,MUTED,bottom=654)
        if not self.draft:
            d=self.metric('loss',age=10_000_000,agree=True)
            early=self.metric('loss',age=T,agree=True)
            late=self.data('outcomes')
            wide=late[(late.group=='main')&(late.age==10_000_000)&(late.B==1)&
                      (late.qc0>10)&(late.psi_at>90)&(late.status=='active')]
            assert len(wide)==6 and set(wide.id)=={72,73} and wide.a_at.between(2.99,3.01).all()
            assert (wide.c10==0).all()
            msg=(f'By 10 Myr, the combined loss count was {pair(d)}, compared with {pair(early)} by 2 Myr. '
                 'Six planets in draws 72 and 73 with B were retrograde but still near 3 au. In those six runs, '
                 'the pericentre of c never fell below 10 au. A large tilt can develop without close-in migration.')
        else:
            msg='Ten-million-year follow-up pending.'
        self.para(685,msg,bottom=731)
        self.para(754,'The much longer experiment in Yang et al. used different orbital choices and stopping rules. '
            'Its formation fractions cannot be directly transferred to this sample.',9.,12.,MUTED,width=385,bottom=778)
        self.link(R-94,759,'Yang et al. (2025)')

    def survivors(self):
        self.header('Comparison with the observed planet','Which orbits resemble HAT-P-7 b at 2 Myr?')
        self.para(115,f'HAT-P-7 b has an orbital period of {OBSERVED_DAYS:.6f} days. One estimate of its true '
            'spin-orbit angle puts the central 68% interval at 83° to 111°. The simulation criterion '
            'only requires a small, nearly circular orbit. Here the measured period and angle are '
            'shown separately from that classification.',11.,15.5,bottom=167)
        self.section(190,'Every first entry by 2 Myr, including subsequent losses')
        z=self.data('survivors')
        z=z[z.age==T]
        rows=[]
        labels={'hot':'HJ','open':'Open','loss':'Lost','outside':'Outside'}
        active=[]
        for group in GROUPS:
            w=z[z.group==group].sort_values('j')
            for i,v in enumerate(w.itertuples()):
                hot=v.outcome=='hot'
                if hot: active.append(len(rows)+1)
                rows.append([NAMES[group] if not i else '',str(v.j),'Yes' if v.B else 'No',
                             f'{v.period_first_d:.3f}',f'{v.psi_first:.1f}°',labels[v.outcome],
                             f'{v.period_d_32:.3f}' if hot else '–',f'{v.psi_deg_32:.1f}°' if hot else '–',
                             f'{v.loss_yr_32/1e6:.3f}' if v.outcome=='loss' else '–'])
        assert len(rows)<=18
        self.table(215,['Calculation','ID','B','P entry','Tilt entry','2 Myr','P at 2','Tilt at 2','Loss Myr'],
                   rows,[0,119,151,207,259,316,373,435,SPAN],rowh=17.7,size=9.4,head=8.9,accent=active)
        self.para(559,'P is the instantaneous two-body period in days. Shading marks hot Jupiters (HJ) at 2 Myr. '
            'After entry the table uses the finer step size when both validated integrations agree on the '
            'outcome. Open means insufficient coverage or disagreement. A dash means the value does not apply '
            'or is unknown. The weaker planetary tide produced no entries.',9.45,13.3,MUTED,bottom=604)
        self.section(632,'Two observables constrain the interpretation')
        hot=z[z.outcome=='hot']
        if len(hot):
            close=hot.iloc[hot.delta_period_pct_32.abs().argmin()]
            n=int(hot.in_psi_interval.eq(1).sum())
            where=NAMES[close.group][0].lower()+NAMES[close.group][1:]
            s=(f'The closest period among the resolved hot Jupiters was {close.period_d_32:.3f} days '
               f'({where}, branch {int(close.j)}), with a tilt of {close.psi_deg_32:.1f}°. '
               f'Of {len(hot)} surviving cases, {n} fell inside the quoted tilt interval at both step sizes.')
        else:
            assert self.draft
            s='Common-age follow-up pending.'
        self.para(654,s,bottom=700)
        gap=one(z,group='rep',j=159).loss_gap_yr
        self.para(718,f'For branch 159 in the new sample both solutions give loss by 2 Myr, yet the loss times differ by '
            f'{gap:,.0f} years. The calculations share assumptions and some starting orbits. Their rows cannot be '
            'combined into a formation rate.',9.8,13.4,MUTED,bottom=749)
        self.refs(767,['NASA Exoplanet Archive','Lund et al. (2014), §5'])

    def joint_match(self):
        self.header('Observed orbit','Period and tilt have to agree at the same time')
        p=self.data('survivors')
        at=p[p.age==T]
        alive=at[at.outcome=='hot']
        samples=self.data('sampled_matches')
        direct=samples[samples.series=='direct']
        assert len(at)==len(direct)==18
        if not self.draft:
            assert not at.outcome.eq('open').any() and len(samples)==3*len(at)
        closest=direct.loc[direct.delta_pct.abs().idxmin()]
        band=samples[samples.band_times>0]
        best=band.loc[band.band_delta_pct.abs().idxmin()]
        assert set(zip(band.group,band.j))=={('full',125)} and best.series=='direct'
        assert (closest.group,closest.j)==('tight',73)
        self.para(115,f'The vertical line marks the {OBSERVED_DAYS:.3f}-day period of HAT-P-7 b. The shaded strip '
            'spans one published 68% interval for the true spin-orbit angle. A planet resembling HAT-P-7 b '
            'in both measures would lie on the dark segment of that line.',11.,15.4,bottom=162)
        self.circle(L+4,186,3.6,BLUE)
        self.text(L+14,189,'Without B',9.7,BOLD,BLUE)
        self.box(L+100,182.5,7,7,RUST)
        self.text(L+114,189,'With B',9.7,BOLD,RUST)
        self.box(L+193,180,15,11,PALE)
        self.text(L+215,189,'83° to 111°',9.7,BOLD,TEAL)
        self.line(L+319,180,L+319,192,TEAL,3.3)
        self.text(L+329,189,'Observed period within interval',9.7,BOLD,TEAL)
        y0,y1=238,456
        def Y(a): return y1-(y1-y0)*a/120.
        for i,(data,when,kp,kt) in enumerate([(at,'At first entry','period_first_d','psi_first'),
                                                (alive,'At 2 Myr','period_d_32','psi_deg_32')]):
            left=L+28+i*(SPAN/2+3)
            right=left+SPAN/2-32
            def X(v): return left+(right-left)*math.log(v/.5)/math.log(12.)
            self.text(left,217,when,11.6,BOLD)
            self.text(right,217,f'{len(data)} orbits',10.,REG,MUTED,'right')
            self.box(left,Y(111.),right-left,Y(83.)-Y(111.),PALE)
            for v in [0,30,60,90,120]:
                self.line(left,Y(v),right,Y(v),LINE,.55)
                self.text(left-6,Y(v)+3,f'{v}°',8.8,REG,MUTED,'right')
            for v in [.5,1.,1.5,2.,3.,4.,6.]:
                self.line(X(v),y1,X(v),y1+4,MUTED,.6)
                self.text(X(v),y1+16,f'{v:g}',9.,REG,MUTED,'center')
            self.text((left+right)/2,y1+35,'Period in days (log scale)',9.5,BOLD,MUTED,'center')
            x=X(OBSERVED_DAYS)
            self.line(x,y0,x,y1,TEAL,.95)
            self.line(x,Y(111.),x,Y(83.),TEAL,3.3)
            for r in data.itertuples():
                u,v=X(getattr(r,kp)),Y(getattr(r,kt))
                assert left<=u<=right and y0<=v<=y1
                if r.B: self.box(u-3.,v-3.,6.,6.,RUST)
                else: self.circle(u,v,3.3,BLUE)
                if not i and r.group=='full' and r.j==125:
                    self.line(u-5,v-1,u-15,v-5,RUST,.8)
                    self.text(u-19,v-3,'Branch 125',9.6,BOLD,RUST,'right')
                if r.group=='tight' and r.j==73:
                    self.line(u+5,v,u+24,v+4,RUST,.8)
                    self.text(u+28,v+7,'73',9.6,BOLD,RUST)
                if r.group=='main' and r.j==20:
                    self.text(u-8,v-5,'20',9.6,BOLD,BLUE,'right')
        self.para(514,'Vertical position gives the angle between the orbit and the stellar spin. Each panel uses the '
            'five ensembles. Several points overlap and some initial states recur under different settings. '
            'At 2 Myr, the finer step supplies the coordinates after both solutions agree on survival.',
            9.55,13.,MUTED,bottom=548)
        self.section(578,'What if the best match fell between the reporting ages?')
        self.para(600,f'We checked {int(direct.times.sum()):,} archived hot-Jupiter states during direct follow-up. '
            f'The closest period was {closest.period_d:.3f} days, {abs(closest.delta_pct):.1f}% short, '
            f'at a tilt of {closest.psi_deg:.1f}° (tighter tolerance, branch 73). Branch 20, the sole baseline '
            'survivor at 10 Myr, had a much longer period.',bottom=647)
        self.box(L,661,SPAN,83,PALE)
        self.para(682,f'Across the direct observations and both extensions, only the all-mass run of branch 125 '
            f'entered the shaded strip as a hot Jupiter. Its closest period there was {best.band_period_d:.3f} days, '
            f'{abs(best.band_delta_pct):.1f}% short. Sparse outputs can miss a closer passage. These times '
            'are correlated and do not measure a formation probability.',10.45,14.3,INK,L+12,SPAN-24,bottom=737)
        self.refs(768,['NASA Exoplanet Archive','Lund et al. (2014), §5'])

    def earlier(self):
        self.header('Earlier experiment   /   1 Myr','What the original 192 outcomes tell us')
        self.para(116,'The original experiment used an orbit sample weighted by imaging, without KPF. We recovered '
            'every outcome label from Figure 6 and the initial pericentre groups from Figure 7. The original '
            'starting orbits remain unavailable. Identical draw numbers refer to different orbits in the two studies.',
            11.,15.3,bottom=169)
        old=self.data('earlier_contrasts')
        def previous(subset,name):
            return one(old,subset=subset,endpoint=name)
        self.section(201,'B added 15 early stops in the wider group')
        self.para(221,'Each count is without B / with B. The groups use the initial pericentre of c. '
            'The old experiment stopped at first hot-Jupiter entry or at a competing event.',
            9.7,13.2,MUTED,bottom=245)
        groups=[('qc0_gt10','Above 10 au'),('qc0_le10','At or below 10 au'),('all','All pairs')]
        rows=[]
        for subset,label in groups:
            entry=previous(subset,'HJ')
            stop=previous(subset,'other_stop')
            remain=' / '.join(str(int(entry.pairs-entry[k]-stop[k])) for k in ('without','with_B'))
            rows.append([label,str(int(entry.pairs)),pair(entry),pair(stop),remain])
        self.table(266,['Initial pericentre','Pairs','First entry','Other stop','Reached 1 Myr'],
                   rows,[0,171,290,397,SPAN],23,10.6,9.6,(1,))
        entry=previous('all','HJ')
        stop=previous('all','other_stop')
        self.para(369,f'Three pairs produced a hot Jupiter only with B and three only without B. The difference was '
            f'zero (95% draw bootstrap interval {interval(entry.lo95_pp,entry.hi95_pp,2,True)} percentage points). '
            f'The rate of other early stops increased by {stop.delta_pp:.2f} percentage points with B '
            f'(paired p = {fmt(stop.p_flip)}).',
            10.45,14.3,bottom=412)
        self.section(445,'Why an early stop need not mean a loss')
        ext=lambda name: previous('qc0_gt10',name)
        assert [ext(name).with_B for name in ['disruption','encounter','lost','wide']]==[8,1,4,2]
        self.para(466,'Of the 15 early stops with B in the wider group, eight were disruptions and one was another '
            'encounter. The other six passed 100 au. Four had positive orbital energy relative to A and two '
            'remained bound to A. The old runs stopped there. None of these six exits establishes escape '
            'from the whole system.',10.4,14.4,bottom=521)
        self.box(L,542,SPAN,133,TINT)
        self.text(L+12,564,'The new baseline at the same age',11.5,BOLD,TEAL)
        new=lambda name: self.metric(name,age=1_000_000,subset='qc0_gt10')
        assert new('loss').unknown0+new('loss').unknown1==0
        self.para(585,f'Among {int(new("loss").pairs)} pairs starting above 10 au, c crossed inward in '
            f'{int(new("c10").with_B)} runs with B and none without it. Neither side produced a hot Jupiter. '
            f'With B, {int(new("disrupted").with_B)} planets were disrupted and {int(new("escaped").with_B)} escaped. '
            'No planet was lost in the matching controls. In the closer group, the first-entry counts were '
            f'{pair(self.metric("HJ",age=1_000_000,subset="qc0_le10"))}. '
            'The new integrations continued past 100 au. One apparently unbound planet returned and '
            'was disrupted by the host star.',10.5,14.6,INK,L+12,SPAN-24,bottom=656)
        self.para(704,'The studies differ in starting orbits, force histories, sampling and stopping criteria. '
            'Comparing the totals cannot isolate the effect of KPF. Only the current baseline contributes to '
            'the primary survival estimate.',10.35,14.,bottom=746)
        self.refs(768,['Original report, pp. 13-16','Figure code'])

    def methods(self):
        self.header('Methods and provenance','What these simulations can establish')
        self.section(119,'Orbit assumptions and observational context')
        self.para(140,'A is the host, b is the planet, c is the intermediate companion and B is the wide star. '
            'Planet b starts circular at 3 au. The orbital plane of c starts 10° from b’s plane. '
            'The assumed 0.15 solar-mass star B starts at a semimajor axis of 730 au and eccentricity 0.7, '
            'with inclination drawn uniformly in angle from 40° to 140°. These angles do not reconstruct the primordial system.',
            bottom=204)
        self.para(225,'The original non-KPF input table was unavailable. The new sample uses an exploratory Keck Planet '
            'Finder resample with assumed velocity errors. A separate 2014 Keck masking replay found a 1.04% '
            'peak at 84 mas. Five of six controls had higher peaks in that window. The imaging provides no secure '
            'detection in this replay.',bottom=287)
        self.refs(302,['KPF pilot notes','Keck Observatory Archive','Yang et al., Table 2'])
        self.section(337,'Integration and stopping rules')
        self.para(358,'The baseline uses REBOUND 4.6.0 and REBOUNDx 4.6.2 with IAS15 from time zero, central-source '
            '1PN gravity and spin tides on A and b. Initial rotation periods are 7 days and 10 hours. The lag '
            'is fixed at 1/(2nQ) using the initial planetary mean motion n. The initial Q parameters are '
            '10 million for A and 10,000 for b. The implied lag of b is about 1,060 seconds.',
            bottom=424)
        self.para(446,'Each accepted step tests physical separations and osculating elements. An escape requires '
            'outgoing motion, positive orbital energy relative to the stellar barycentre and a distance above '
            '10,000 au and three times the stellar extent. Close stellar encounters or numerical failures '
            'leave later classifications open. Tides can remove energy from a valid orbit.',bottom=514)
        self.refs(530,['REBOUND','REBOUNDx forces','Tidal lag conventions'])
        self.section(565,'Dependence, uncertainty and checks')
        self.para(586,'Exact two-sided sign-flip tests reverse whole paired draw differences. Percentile intervals use '
            '50,000 bootstrap samples of complete draws. Secondary tests are exploratory and unadjusted. '
            'Missing-data ranges span every possible binary outcome. They are distinct from confidence intervals.',
            bottom=641)
        if self.audit:
            q=self.audit
            a=q['continuations']
            assert q['ias_warnings']==0
            assert q['final_accounting'] and q['tasks']==q['completed_tasks']
            usage=(f'All {q["tasks"]:,} tasks on SJTU Pi 2.0 completed successfully, '
                   f'using {q["elapsed_core_hours"]:.3f} of {q["cap_core_hours"]} core-hours.')
            msg=(f'The audit covered {q["traced_branches"]:,} ensemble branches and '
                 f'{q["accepted_steps"]/1e9:.1f} billion accepted IAS15 steps with zero exhausted-iteration warnings. '
                 f'At 10,000 years, {a["overlap_passes"]} of {a["overlap_checks"]} overlap checks passed. '
                 f'The largest tilt difference was {a["max_absolute_psi_deg"]:.4f}°. '+usage)
        else: msg='Final audit pending.'
        self.para(664,msg,bottom=732)
        self.para(752,'The companion package contains the input states, event histories, checkpoints at the reported ages, '
            'source code, job ledger and independent audit. Start with direct/README.md.',9.6,13.,MUTED,bottom=779)

    def render(self):
        for page in [self.overview,self.matrix,self.sequence,self.loss_curves,self.sensitivity,
                     self.retro,*([self.stellar_tide] if self.has_host else []),
                     self.residence,self.late,self.earlier,self.survivors,self.joint_match,self.methods]:
            page()
        self.finish()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draft',help='Read a partial results directory and write only in tmp/pdfs',type=Path)
    args=p.parse_args()
    folder=args.draft if args.draft else RESULTS
    (HERE/'tmp/pdfs').mkdir(parents=True,exist_ok=True)
    output=HERE/('tmp/pdfs/draft.pdf' if args.draft else 'output/pdf/HAT-P-7-direct.pdf')
    Note(folder,output,bool(args.draft)).render()
