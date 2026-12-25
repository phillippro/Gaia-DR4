"""Render the vector report from tested tables. No native fit package is needed."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfgen.canvas import Canvas

HERE=Path(__file__).resolve().parent
OUT=HERE/'output/pdf/Snowline_selection_EN.pdf'
DOC='https://github.com/phillippro/Gaia-DR4/tree/90359cd1e0169e15730e90cedb4ce2149b37d736/'
GM='https://github.com/kareemelbadry/gaiamock/tree/v1.1.0'
OO='https://arxiv.org/pdf/2612.30798'
GI='https://arxiv.org/pdf/2612.37650'
CH='https://arxiv.org/pdf/2612.33023'
CU='https://arxiv.org/pdf/2603.01808'
HG='https://arxiv.org/pdf/2105.11662'
GROUPS=[('low','0.6 to <0.8'),('mid','0.8 to <1.0'),('high','1.0 to 1.4')]
W,H=595.,842.
L,R=43.,552.
INK,DARK,GREY='#102e43','#294754','#4d6775'
TEAL,PALE,LIGHT='#006e68','#e6f3f0','#d2e4e5'
BLUE,WARM,RULE='#1255a1','#b4491c','#cbdade'
F,B,T='Helvetica','Helvetica-Bold','Times-Bold'
ESAD='https://gea.esac.esa.int/archive/documentation/GDR4/'
FLAME=ESAD+'Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_flame.html'
NSS=ESAD+'Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html'
EPOCHS=ESAD+'Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html'
AIP='https://gaia.aip.de/cms/services/query-interface/'
RELEASE='https://caltech.app.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3'
NN=29
SECTION_LABEL='SELECTION'
MASTHEAD='GAIA DR4     /     GOLD  +  OPENORBIT'


@lru_cache(maxsize=None)
def read(file):
    path=HERE.parent/'host_mass/results'/f'{file[1:]}.tsv' if file.startswith('@') else HERE/'results'/f'{file}.tsv'
    if file.startswith('~'):
        path=HERE/'mass_mix/results'/f'{file[1:]}.tsv'
    with path.open(encoding='utf8') as inp:
        return list(csv.DictReader(inp,delimiter='\t'))


def get(file,**keys):
    hits=[r for r in read(file) if all(r[k]==str(v) for k,v in keys.items())]
    if len(hits)!=1:
        raise ValueError((file,keys,len(hits)))
    return hits[0]


def fmt(x,d=2):
    return f'{float(x):.{d}f}'.replace('-','−')


def pct(x,d=1):
    return fmt(100*float(x),d)+'%'


def integer(x):
    return f'{round(float(x)):,}'


def txt(x,y,s,size=10,font=F,color=INK,align='left'):
    name=str(s)
    width=c.stringWidth(name,font,size)
    left=x-{'left':0,'right':width,'mid':width/2}[align]
    if left<26 or left+width>569 or y<20 or y>825:
        raise ValueError(f'Margin at {x}, {y} for {name}')
    c.setFillColor(HexColor(color))
    c.setFont(font,size)
    c.drawString(left,H-y,name)
    return width


def body(y,s,end,size=11.25,leading=15.2,x=L,width=R-L,color=DARK):
    lines=simpleSplit(s,F,size,width)
    last=y+(len(lines)-1)*leading
    if last>end:
        raise ValueError(f'Paragraph ends {last} beyond {end} for {s[:55]}')
    for i,t in enumerate(lines):
        txt(x,y+i*leading,t,size,F,color)


def line(x,y,x1,y1,color=RULE,w=.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(w)
    c.line(x,H-y,x1,H-y1)


def dot(x,y,r,color):
    c.setFillColor(HexColor(color))
    c.circle(x,H-y,r,stroke=0,fill=1)


def rect(x,y,w,h,col):
    c.setFillColor(HexColor(col))
    c.rect(x,H-y-h,w,h,stroke=0,fill=1)


def link(x,y,label,url):
    w=txt(x,y,label,8.5,B,TEAL)
    line(x,y+2,x+w,y+2,TEAL,.45)
    c.linkURL(url,(x,H-y-5,x+w,H-y+10),relative=0)
    return x+w+13


def page(n,tag,title,lead,links):
    c.bookmarkPage(f'p{n}')
    c.addOutlineEntry(title,f'p{n}')
    txt(L,38,MASTHEAD,9,B,TEAL)
    txt(R,38,tag.upper(),9,B,GREY,'right')
    line(L,50,R,50,TEAL,1.35)
    txt(L,87,title,26.3,T)
    body(112,lead,145,11.95,15.9)
    line(L,790,R,790)
    txt(L,810,'DEC 2026   /   ESA, Gaia, DPAC',8.,B,GREY)
    x=181
    for k,url in links:
        x=link(x,810,k,url)
    if x>466:
        raise ValueError('Footer links too long')
    txt(R,810,f'{SECTION_LABEL}    /    {n} OF {NN}',8.5,B,TEAL,'right')


def section(y,s):
    txt(L,y,s,14,B)


def note(y,h,title,s):
    rect(L,y,R-L,h,PALE)
    rect(L,y,3,h,TEAL)
    txt(L+14,y+20,title,11.3,B,TEAL)
    body(y+38,s,y+h-8,10.7,14.15,L+14,R-L-25)


def table(y,pos,head,rows,bold=None,step=23,fs=10.3,hs=9.4):
    rect(L,y-15,R-L,22,INK)
    for j,row in enumerate([head,*rows]):
        if j==0:
            font,col,size=B,'#ffffff',hs
        else:
            col,font,size=INK,B if j-1==bold else F,fs
            if j-1==bold:
                rect(L,y-step+7,R-L,step,PALE)
            line(L,y+7,R,y+7)
        prev=0
        if len(pos)!=len(row):
            raise ValueError(row)
        for k,(x,s) in enumerate(zip(pos,row)):
            w=c.stringWidth(s,font,size)
            start=x-w if k else x
            if prev+6>start:
                raise ValueError(f'Table at {y} has only {start-prev:.1f} pt before {s}')
            txt(x,y,s,size,font,col,'right' if k else 'left')
            prev=x if k else x+w
        y+=step


def page_one():
    page(1,'Observed candidates','A nearly fixed period across stellar masses',
         'The peak stays near 1,400 days in the original 461 systems and in 448 nearby detections. It moves much less than the nominal snow line predicts. Around higher-mass stars we miss most orbits just beyond the line.',
         [('Snowline',DOC+'gold/snowline'),('El-Badry et al.',OO),('Gilbert et al.',GI)])
    primary=get('apparent_scaling',sample='primary')
    section(175,'Period of the concentration')
    txt(L,194,'Orbital period in days',9.5,B,GREY)
    line(294,190,312,190,TEAL,2.2)
    dot(303,190,3.25,TEAL)
    txt(318,194,'Detected',9.2,B,TEAL)
    line(382,190,400,190,WARM,2.1)
    txt(406,194,'Nominal snow line',9.2,B,WARM)
    xp=lambda m:90.+(m-.6)*432/.65
    yp=lambda d:366.-(d-1000.)*151/1000.
    for val in [1000,1250,1500,1750,2000]:
        y=yp(val)
        line(90,y,522,y)
        txt(81,y+3,integer(val),9.4,F,GREY,'right')
    for v in [.6,.7,.8,.9,1.,1.1,1.2]:
        x=xp(v)
        line(x,366,x,370,GREY)
        txt(x,382,fmt(v,1),9.4,F,GREY,'mid')
    txt(305,400,'Median stellar mass in each group (solar masses)',9.5,B,GREY,'mid')
    bins=[get('@host_bins',sample='oo_5_20',group=g) for g,_ in GROUPS]
    for quantity,color in [('snow_days',WARM),('period_days',TEAL)]:
        prev=None
        for (key,_),detail in zip(GROUPS,bins):
            row=get('@modes',sample='oo_5_20',width_dex='0.075',group=key,quantity=quantity)
            x=xp(float(detail['median_host_msun']))
            y=yp(float(row['mode']))
            if prev:
                line(*prev,x,y,color,2.1)
            prev=x,y
            if quantity=='period_days':
                y1,y2=yp(float(row['lo'])),yp(float(row['hi']))
                line(x,y1,x,y2,color,1.1)
                for u in (y1,y2):
                    line(x-4,u,x+4,u,color,1.1)
                ty=y2-9 if key=='low' else y1+19
                rect(x-16,ty-9,32,12,'#ffffff')
                txt(x,ty,integer(row['mode']),10,B,color,'mid')
                dot(x,y,4.1,color)
            else:
                rect(x-3,y-3,6,6,color)
                tx=x-13 if key=='mid' else x
                ty=y+14 if key=='low' else y-13
                rect(tx-16,ty-9,32,12,'#ffffff')
                txt(tx,ty,integer(row['mode']),10,B,color,'mid')
    body(421,'The stellar bins span 0.6–0.8, 0.8–1.0 and 1.0–1.4 solar masses, with 210, 163 and 88 stars. We smooth log period at 0.1125 dex. Bars show 95% host bootstrap intervals. The reference radius in au is 2.7 times the mass in solar units.',453,10.45,13.8,color=GREY)
    section(479,'How quickly does the peak move?')
    body(501,'We fitted the peak radius as a power of stellar mass while allowing its location at one solar mass to vary. The best fit is '+fmt(primary['centre_au'])+' au with exponent '+fmt(primary['alpha'],3)+'. A fixed period gives approximately one third. The nominal snow line gives one.',547)
    rows=[]
    for sample,title in [('primary','All unflagged'),('outside_gold','Outside GOLD'),('common_q','Common mass ratio')]:
        r=get('apparent_scaling',sample=sample)
        rows.append([title,r['n'],fmt(r['alpha'],3),fmt(r['host_lo'],3)+' to '+fmt(r['host_hi'],3),
                     fmt(r['sky_lo'],3)+' to '+fmt(r['sky_hi'],3)])
    table(573,[51,224,302,423,543],['Sample','Stars','Exponent','Host 95% range','Sky 95% range'],rows,bold=0)
    body(674,'We require zero warnings, 5 to below 20 Jupiter masses under a dark model and distance within 500 pc. The last row restricts companion-to-star mass ratios to 0.00796–0.01364. We resample hosts or 12 sky cells.',706,10.65,14.)
    note(713,62,'The intrinsic trend remains unresolved',
         'The observed ratio of high- to low-mass periods is 1.026 (95% interval 0.946 to 1.102). The nominal ratio of 1.581 describes orbits exactly on the line before selection.')
    c.showPage()


def page_fields():
    page(12,'Native field experiments','Outer orbits are often lost or misplaced',
         'In 17 Gaia fields with resampled noise, only one of 812 outer injections around stars of at least one solar mass yielded an accepted period within 5% of the truth.',
         [('GJCC 0.5',DOC+'gjcc-multipeak/evaluation'),('GJCC 0.6',DOC+'gjcc-multipeak/v06'),('OpenOrbit',OO)])
    section(175,'Recovery on the same stars')
    body(196,'Each star contributes its mean success rate in each band. Only stars with both central and outer injections enter the bars. Repeated trials around a single star share its Gaia observing schedule.',229,10.8,14.3)
    x0,x1=174,497
    xp=lambda v:x0+(x1-x0)*v/.18
    for p in [0,.05,.10,.15]:
        x=xp(p)
        line(x,257,x,397,LIGHT,.75)
        txt(x,411,pct(p,0),9,F,GREY,'mid')
    rect(269,231,13,8,TEAL)
    txt(288,239,'Central band',9.6,B,TEAL)
    rect(386,231,13,8,WARM)
    txt(405,239,'Outer band',9.6,B,WARM)
    rows=[]
    for i,(key,label) in enumerate(GROUPS):
        a=get('paired_fields',cohort='both',noise='empirical',group=key)
        y=263+48*i
        txt(46,y+7,label,10.8,B)
        txt(46,y+21,a['stars']+' matched stars',9,F,GREY)
        for name,offset,color in [('mean_centre',0,TEAL),('mean_outer',14,WARM)]:
            val=float(a[name])
            yy=y+offset
            rect(x0,yy-5,xp(val)-x0,9,color)
            txt(xp(val)+6,yy+3,pct(val,2),9.6,B,color)
        r=get('native_fields',cohort='both',noise='empirical',group=key,band='outer')
        t=get('native_fields',cohort='both',noise='empirical',group=key,band='outer_full')
        rows.append([label,r['stars'],r['trials'],r['detected'],r['within5'],t['within5']+' / '+t['trials']])
    section(444,'All outer injections, including unmatched stars')
    table(474,[51,185,259,341,430,543],['Solar masses','Stars','Trials','Admitted','Within 5%','Full band'],rows,bold=2)
    body(573,'The centre spans ±0.075 dex around the nominal radius. The outer band spans +0.075 to +0.225 dex. The last column restricts the comparison to cases where the whole outer band fits below the 4,000-day injection ceiling.',611,10.8,14.4)
    body(636,'The 735 and 564 eligible stars include 683 and 515 with no accepted OpenOrbit orbit, respectively. Only 1,212 stars received a 5–20 Jupiter-mass draw. The two archives provide 13,463 distinct geometries with paired controls and two noise choices.',687,10.8,14.4)
    note(698,76,'Replaying the 12 original fields',
         'We matched every archived admission, control and 5% recovery decision on 11,974 geometries under both noise recipes. With resampled noise, zero warnings and the fitted companion-mass cut reduce the 656 accurate detections to 517.')
    c.showPage()


def page_two():
    page(2,'Stellar masses and orbit fits','The period trend survives mass changes',
         'We shifted all stellar masses by up to 10%, recalculated companion masses at fixed astrometric mass function and reapplied both mass cuts. The high-to-low peak period ratio stayed between 0.99 and 1.04.',
         [('Candidate sample',DOC+'gold/snowline'),('Gaia NSS masses',NSS),('Gaia FLAME',FLAME)])
    section(175,'Period peaks for the same host-mass intervals')
    rows=[]
    for label,sel,key in [('OpenOrbit, no warnings','zero','OO'),('OpenOrbit, warnings retained','screened','OO'),
                          ('Gaia NSS','screened','NSS'),('Shared stars, OpenOrbit','shared','OO'),
                          ('Shared stars, NSS','shared','NSS')]:
        r=get('pipeline_scaling',selection=sel,pipeline=key)
        rows.append([label,integer(r['n']),*[integer(r[g]) for g,_ in GROUPS],fmt(r['ratio'],3)])
    table(205,[51,247,322,396,470,543],
          ['Selection after screening','Stars','Low (d)','Middle (d)','High (d)','Ratio'],rows,bold=0,step=22)
    body(342,'The ratio divides the high-mass peak by the low-mass peak. Retaining all warnings moves the peak to about 1,700 days. On the 372 shared stars, changing the fit moves 17 orbits across a band boundary. Both fits use Gaia measurements.',379,10.65,14.)
    section(413,'How much depends on the mass estimate?')
    rows=[]
    for code,label in [('M_nss','NSS mass from orbit'),('mass_flame','FLAME from XP'),
                       ('mass_flame_spec','FLAME from RVS')]:
        orig=get('independent_scaling',case=code+'_paired_reference')
        r=get('independent_scaling',case=code+'_paired_replaced')
        rows.append([label,integer(r['n']),r['reassigned'],fmt(orig['ratio'],3),
                     fmt(r['ratio'],3),fmt(r['alpha'],3)])
    table(445,[51,219,294,374,460,543],
          ['Mass estimator','Paired','New bin','Old ratio','New ratio','Exponent'],rows,step=23)
    body(542,'The paired check holds each list fixed. XP photometric masses move 132 hosts between bins. RVS spectra cover fewer stars. Ratios here use a faster smoothing grid. For the original 461 stars the two grids give ratios that differ by less than 0.001.',592,10.8,14.4)
    body(612,'We then recalculated companion masses for all 8,274 screened systems within 500 pc with zero warnings. Reapplying both mass cuts with XP masses adds 24 and loses 10, giving 475 hosts and a ratio of 1.046. With available RVS masses we find 385 hosts and a ratio of 1.028.',668,10.8,14.4)
    note(695,78,'A small change at the companion-mass boundary',
         'The archived mass cut uses the raw fitted parallax. Correcting its bias and using the released mass conversion adds two hosts and removes four. The remaining 459 have a high-to-low ratio of 1.019. We preserve the original convention for the 461-star experiment.')
    c.showPage()


def page_profiles():
    page(3,'Orbit and mass uncertainty','Allowing orbits to cross the sample limits',
         'After refitting 916 systems, we allowed objects to enter or leave on every draw. The median period ratio is 1.039. Accounting for uncertain orbits widens the interval but does not restore a large shift.',
         [('Gaia epochs',EPOCHS),('Long-period fitter','https://github.com/kareemelbadry/gaiamock/blob/v1.1.0/src/gaiamock/dr4/long_period.py'),('FLAME flags',FLAME)])
    section(174,'High-to-low period peak ratio after reselection')
    txt(L,195,'Model change',9.3,B,GREY)
    txt(543,195,'Median and central 95%',9.3,B,GREY,'right')
    xp=lambda v:192+212*(v-.88)/.34
    for tick in [.90,1.,1.1,1.2]:
        x=xp(tick)
        line(x,205,x,403,TEAL if tick==1. else RULE,1.1 if tick==1. else .7)
        txt(x,419,fmt(tick,1),9.4,B if tick==1. else F,GREY,'mid')
    for i,(key,label) in enumerate([
        ('adopted','Orbit and host draws'),('log_prior','Log-period prior'),
        ('parallax_cmd','Resampled distance'),('stellar_10pct','Scatter in log mass'),
        ('flame_point','XP mass estimate'),('flame_uncertainty','XP with mass errors'),
        ('flame_high_snr','Higher quality XP')]):
        r=get('expanded_scaling',case=key)
        y=220+28*i
        v=[float(r['ratio_'+k]) for k in ('lo','median','hi')]
        col=TEAL if i==0 else BLUE
        txt(46,y+3.5,label,10.4,B if i==0 else F)
        line(xp(v[0]),y,xp(v[2]),y,col,1.5)
        for x in (v[0],v[2]):
            line(xp(x),y-3,xp(x),y+3,col,1.)
        dot(xp(v[1]),y,3.4,col)
        z=[fmt(t,3) for t in v]
        txt(543,y+3.5,f'{z[1]}  ({z[0]} to {z[2]})',10.,B if i==0 else F,col,'right')
    body(446,'A ratio of one means equal periods. All rows resample the reselected stars 4,096 times. The first uses the adopted stellar masses. Other rows change one assumption or use XP masses. The log-mass scatter has standard deviation 0.10.',489,10.55,14.,color=GREY)
    section(515,'Why individual membership still matters')
    body(538,'We refitted 39,814 Gaia transits for the original 461 stars. Every admission and zero warning mask was recovered. The largest fractional difference in the fitted period was below 0.000001. The expanded set adds 455 possible entrants.',580,10.8,14.4)
    body(604,'Each star contributes 2,048 joint draws of period, eccentricity, parallax and photocentre motion. We solve for the companion mass on each draw. A typical realization loses 24 original members and gains 24 others. The apparent radius exponent is 0.377 (0.224 to 0.523).',662,10.8,14.4)
    note(682,91,'What the intervals leave out',
         'The orbit calculation is conditional on the fitted solution. It can miss alternative periods and objects outside the expanded mass range. We used the long-period sampler on shorter orbits as a sensitivity check. The XP error test uses the catalogue limits and ignores covariance with the orbit. Most of these XP estimates carry an uncertainty caution.')
    c.showPage()


def page_survey():
    page(4,'Counted Gaia sample','A separate check within 200 parsecs',
         'Among 339,385 eligible Gaia stars we find 448 unflagged OpenOrbit candidates. Their high-to-low period ratio is 0.966 (95% range 0.876 to 1.063). Three hundred stars also appear in the original sample.',
         [('Gaia Archive',EPOCHS),('AIP archive',AIP),('OpenOrbit v2.4',RELEASE)])
    section(173,'What fraction of the parent sample passes each cut?')
    rows=[]
    for key,title in [*GROUPS,('all','All')]:
        r=get('volume_census',case='primary',group=key)
        rows.append([title,integer(r['stars']),integer(r['admitted']),integer(r['unflagged']),
                     integer(r['selected']),fmt(r['rate_per_10000'],1)])
    table(203,[51,222,310,394,463,543],
          ['Solar masses','Eligible','Any entry','No warning','5 to <20','Per 10,000'],rows,bold=3)
    body(322,'Measured parallax must be at least 5 mas at a signal-to-noise ratio of 10 or more. We require G from 6 to below 15, BP−RP from 0.3 to below 2.1, and colour within 0.15 mag of a single-star dwarf sequence. The final cut uses the bias-corrected orbit and a dark companion of 5 to below 20 Jupiter masses.',372,10.55,14.1)
    section(403,'The highest-mass group peaks well inside the nominal line')
    txt(L,424,'Solar masses',9.5,B,GREY)
    dot(209,421,3.5,TEAL)
    txt(218,424,'Detected peak and 95% range',9.35,B,TEAL)
    rect(383,418,6,6,WARM)
    txt(396,424,'At the nominal radius',9.35,B,WARM)
    xp=lambda p:167+(p-1000)*362/1000.
    for v in [1000,1200,1400,1600,1800,2000]:
        x=xp(v)
        line(x,438,x,568,LIGHT)
        txt(x,584,integer(v),9.2,F,GREY,'mid')
    for i,(g,title) in enumerate(GROUPS):
        r=get('volume_census',case='primary',group=g)
        y=455+i*47
        txt(47,y+3.5,title,10.6,B)
        txt(47,y+16,r['selected']+' detections',9,F,GREY)
        a,x,b,p=[xp(float(r[k])) for k in ['mode_lo','mode','mode_hi','nominal']]
        line(a,y,b,y,TEAL,1.5)
        for u in (a,b):
            line(u,y-3,u,y+3,TEAL,1.1)
        dot(x,y,3.6,TEAL)
        rect(p-3,y-3,6,6,WARM)
        txt(x-4 if i==1 else x,y+16,integer(r['mode']),9.7,B,TEAL,'mid')
        txt(p+8 if i==1 else p,y-9 if i==1 else y+16,integer(r['nominal']),9.7,B,WARM,'mid')
    txt(348,602,'Period in days',9.7,B,GREY,'mid')
    body(628,'Of 117 detections in the upper group, 40 are in the central snow-line band and none in the adjacent outer band. The central band contains 204 of all 448 detections. Centring the same logarithmic window at a fixed 1,620 days gives 219.',664,10.75,14.5)
    note(689,85,'The denominator changes what can be measured',
         'We retain 310,657 stars with no OpenOrbit entry. Absence can have several causes. The 13.2 detections per 10,000 stars measure a catalogue fraction. A planet frequency would require calibrated detection probabilities and contamination rates.')
    c.showPage()


def page_matched():
    page(5,'Counted Gaia sample','Two fits to the same stars',
         'The Gaia non-single-star catalogue (NSS) selects more systems. On the 412 shared hosts, the two sets of periods give almost the same mass trend. Both analyses use Gaia observations.',
         [('Gaia NSS',NSS),('FLAME',FLAME),('Gaia candidates','https://gaia.aip.de/metadata/gaiadr4/gaia_exoplanet_candidates/')])
    section(174,'Overlap among the 339,385 eligible stars')
    rows=[]
    for key,title in [*GROUPS,('all','All')]:
        r=get('volume_nss_overlap',case='sig5',group=key)
        m=get('volume_nss_agreement',case='sig5',group=key)
        rows.append([title,*[integer(r[k]) for k in ('both','oo_only','nss_only','neither')],m['agree5']])
    table(204,[51,183,283,360,453,543],['Solar masses','Both','OpenOrbit only','NSS only','Neither','Within 5%'],rows,bold=3)
    body(323,'Use the same host masses and fitted companion limits. For NSS, take an astrometry-only orbital fit with significance at least five, using the first orbit of a multiple solution. Of 412 shared sources, 338 have periods agreeing within 5% and 411 within 20%.',360,10.75,14.5)
    section(394,'The high-to-low ratio stays close to one')
    rows=[]
    for label,key,where in [
        ('NSS, reference','volume_nss_scaling',dict(case='sig5')),
        ('Shared, OpenOrbit fit','volume_nss_scaling',dict(case='both_OO')),
        ('Shared, NSS fit','volume_nss_scaling',dict(case='both_NSS')),
        ('OpenOrbit, XP masses','volume_stellar_scaling',dict(case='XP_recut')),
        ('OpenOrbit, RVS masses','volume_stellar_scaling',dict(case='RVS_recut')),
        ('OpenOrbit, HR diagram','volume_screen_scaling',dict(case='HRD_090',pipeline='OO')),
        ('OpenOrbit, up to 100 pc','volume_scaling',dict(case='near')),
        ('OpenOrbit, 100 to 200 pc','volume_scaling',dict(case='far'))]:
        r=get(key,**where)
        rows.append([label,r['n'],fmt(r['ratio'],3),fmt(r['ratio_lo'],3)+' to '+fmt(r['ratio_hi'],3),fmt(r['alpha'],3)])
    table(425,[51,246,318,451,543],['Comparison','Stars','Ratio','Host 95% range','Exponent'],rows,step=21.5)
    body(625,'For Gaia XP and RVS masses we repeat both mass cuts on the full colour-selected sample with estimates. The HR-diagram check requires at least 90% reported probability of a companion below 20 Jupiter masses. The exponent describes the fitted radius trend on page 1.',674,10.7,14.3)
    note(693,80,'The two candidate lists have different definitions',
         'Only 701 of the 1,800 hosts in the project GOLD list appear in Gaia’s public candidate table. Of the 448 nearby OpenOrbit systems, 421 are in that table and 235 are in GOLD. These matches are by source and can correspond to a different orbit.')
    c.showPage()


def page_excess():
    page(6,'Tests by mass','Central counts agree with shuffled periods',
         'If periods are reassigned among similar detections, all three counts near the nominal snow line lie inside their expected ranges. The original 461-star sample gives the same conclusion.',
         [('Host mass study',DOC+'gold/snowline'),('OpenOrbit',OO),('Gaia NSS',NSS)])
    section(175,'Number inside the central band within 200 pc')
    rows=[]
    for key,title in [*GROUPS,('all','All')]:
        r=get('local_shuffle',case='survey',group=key,width='0.075')
        rows.append([title,r['n'],r['central'],fmt(r['expected'],1),r['lo']+' to '+r['hi'],fmt(r['upper'],3)])
    table(205,[51,190,275,356,464,543],
          ['Solar masses','Stars','Observed','Expected','95% range','Upper tail'],rows,bold=3)
    body(324,'The band spans 0.84 to 1.19 times the nominal radius (±0.075 dex). We shuffled fitted periods 10,000 times within companion-mass and distance groups. The upper tail is the fraction with at least as many central detections as observed, with a one-count correction.',370,10.8,14.3)
    section(406,'Where do the orbits fall relative to the line?')
    txt(L,429,'Median orbital radius divided by nominal radius, with 95% host intervals',9.8,B,GREY)
    xp=lambda i:81.+i*62.
    yp=lambda v:608.-(v-.5)*154./.8
    for v in [.5,.7,.9,1.,1.1,1.3]:
        y=yp(v)
        line(68,y,538,y,WARM if v==1. else RULE,1.25 if v==1. else .7)
        txt(60,y+3,fmt(v,1),9.3,B if v==1. else F,WARM if v==1. else GREY,'right')
    for j,(label,title,color) in enumerate([('OO','OpenOrbit',TEAL),('NSS','Gaia NSS',BLUE)]):
        x0=333+j*105
        dot(x0,446,3.4,color)
        txt(x0+8,449,title,9.5,B,color)
        rows=[r for r in read('volume_fine') if r['primary']=='True' and r['pipeline']==label]
        for i,r in enumerate(rows):
            x=xp(i)+12*j
            y1,ym,y2=[yp(float(r[k])) for k in ['scaled_lo','median_scaled_radius','scaled_hi']]
            line(x,y1,x,y2,color,1.15)
            for y in (y1,y2):
                line(x-3.3,y,x+3.3,y,color,1.1)
            dot(x,ym,3.5,color)
            if j==0:
                t=fmt(r['stellar_lo'],1)+'–'+fmt(r['stellar_hi'],1)
                txt(x+6,625,t,9.45,B,GREY,'mid')
                txt(x+6,641,r['n'],9.6,B,color,'mid')
    txt(58,641,'N',9.6,B,TEAL,'right')
    txt(302,661,'Host mass in solar units and number of OpenOrbit detections',9.7,B,GREY,'mid')
    note(688,86,'A falling ratio need not mean inward migration',
         'A nearly fixed detected period gives this pattern because the nominal radius increases faster with stellar mass than the orbit does. The shuffle preserves the detected period distribution. It cannot account for sensitivity to period that differs by host mass. We test that effect with injections.')
    c.showPage()


def page_thresholds():
    page(7,'Quality and measurement errors','The result survives stricter cuts',
         'Nearby stars with uncertain masses can move into and out of the sample. The period ratio remains close to one when we repeat the selection. Stricter cuts on orbital amplitude give a similar answer.',
         [('Gaia transits',EPOCHS),('FLAME',FLAME),('Orbit fitter',GM)])
    section(174,'Repeating the mass cuts within 200 pc')
    rows=[]
    for key,label in [('selected_only','Allow exits only'),('adopted','Allow exits and entries'),
                      ('matching_refit','Require local agreement'),('log_prior','Log-period prior'),
                      ('stellar_10pct','10% log-mass scatter'),('parallax_cmd','Resample distance'),
                      ('flame_uncertainty','XP masses with errors')]:
        r=get('volume_orbit_scaling',case=key)
        rows.append([label,r['n_possible'],fmt(r['ratio_median'],3),
                     fmt(r['ratio_lo'],3)+' to '+fmt(r['ratio_hi'],3),fmt(r['alpha_median'],3)])
    table(204,[51,259,333,456,543],['Input','Possible stars','Ratio','95% range','Exponent'],rows,bold=1,step=21)
    body(379,'We refit 726 orbits and resample 4,096 times, including possible entrants. In the second row, the median losses and gains are 23 and 21. With XP errors, some stars enter a different host group. The median ratio still falls well short of the reference ratio of 1.62.',421,10.75,14.4)
    section(456,'Changing the required signal-to-noise ratio')
    rows=[]
    for t in ('5','5.5','6','7'):
        v=[]
        for tag in ('target','survey'):
            r=get('precision_scaling',case=tag,threshold=t)
            v+=[r['n'],fmt(r['ratio'],3)]
        rows.append(['Above '+t,*v])
    table(486,[51,246,349,457,543],['Amplitude','Original stars','Period ratio','Nearby stars','Period ratio'],rows,step=21)
    body(599,'The published photocentre amplitude divided by its formal error must exceed the threshold in column one. The two samples share 300 hosts at the original cut. For each sample, stricter cuts remove roughly a fifth of the detections.',643,10.65,14.)
    note(670,102,'We checked the reported significance independently',
         'Across 1,168 distinct refits we reproduced every retained transit count and 1,167 admission and warning decisions. One 4.63 Jupiter-mass source changed status. Its reported significance was 5.13. A local calculation gave 4.89. Analytic derivatives gave 5.04. It lies outside both primary samples. Another long orbit has unstable formal errors (page 14).')
    c.showPage()


def page_upper():
    page(13,'Mass and illumination checks','What changes at higher companion mass?',
         'The interval from 10 to below 20 Jupiter masses gives fewer detections and less precise peaks. The nearby OpenOrbit subgroup alone cannot distinguish equal periods from the nominal shift.',
         [('Gilbert et al.',GI),('Chachan et al.',CH),('Gaia FLAME',FLAME)])
    section(174,'High-to-low peak period ratio for heavier companions')
    rows=[]
    for key,title in [('target','Original OpenOrbit'),('survey','Nearby OpenOrbit'),('nss','Nearby NSS')]:
        r=get('heavy_observed',case=key)
        rows.append([title,r['n'],fmt(r['ratio'],3),fmt(r['ratio_lo'],3)+' to '+fmt(r['ratio_hi'],3),
                     fmt(r['nominal_ratio'],3)])
    table(204,[51,246,330,455,543],['Selection','Stars','Ratio','Host 95% range','Nominal'],rows)
    body(299,'In the highest stellar-mass group, the two OpenOrbit samples have 41 and 66 such companions. Neither sample has a detection in the adjacent outer band. NSS has one out of 120. The two OpenOrbit subsets share 74 hosts.',339,10.8,14.3)
    section(374,'What if the reference radius depends on luminosity?')
    body(396,'For the full 5–20 Jupiter-mass interval, we found 444 nearby hosts with a Gaia XP luminosity estimate. Count the systems within ±0.075 dex of each reference radius on the same 444 stars.',430,10.8,14.3)
    rows=[]
    for k,label in [*GROUPS,('all','All')]:
        r=get('volume_flux',case='XP_paired_original',group=k)
        rows.append([label,r['n'],r['flux_central'],r['linear_central'],r['fixed_central']])
    table(456,[51,202,317,435,543],['Solar masses','Hosts','Fixed flux','Linear in mass','1,620 days'],rows,bold=3,step=21)
    body(567,'For a fixed incident flux, radius is 2.7 au times the square root of today’s luminosity in solar units. The reference period then ranges from a median of 604 days in the lowest group to 2,447 in the highest. A young disk can have a different thermal history.',618,10.8,14.3)
    note(650,119,'How much can the heavier companions tell us?',
         'A fixed period fits the original heavier sample best. In the nearby subset, the gain for a linear peak is only 0.25 against a threshold of 3.06 with synthetic noise, and 0.95 against 3.84 with resampled residuals. Of the selected injections, 7% to 14% start outside the heavier mass interval under a log-flat input. The subsample does not establish a moving peak.')
    c.showPage()


def page_hip():
    page(14,'Long periods','Only one fitted orbit reaches 5 au',
         'Cui et al. study companions out to 20 au. That is a separate question from the peak near 2 to 3 au. The sole fitted orbit beyond 5 au among the 461 candidates is sensitive to the time baseline.',
         [('Cui et al.',CU),('Brandt, HGCA',HG),('Gaia transits',EPOCHS)])
    section(174,'Number of detections by fitted semimajor axis')
    rows=[]
    for k,label in [('target','Original OpenOrbit'),('survey','Nearby OpenOrbit'),('nss','Nearby NSS')]:
        r=get('wide_counts',case=k,minimum='5',maximum='20')
        rows.append([label,r['n'],r['inner'],r['reference'],r['wide'],fmt(r['max_fitted_au'])])
    table(204,[51,209,286,372,455,543],['Selection','Stars','Below 2 au','2 to <5 au','5 to 20 au','Max. (au)'],rows,step=21)
    body(292,'HIP 109601 has a published period of 6,046 days and an amplitude significance of 8.48. A local fit gives 10.31. Analytic derivatives and stable finite differences both give 2.62, below the threshold of five. We retain the entry and test its orbit independently.',330,10.75,14.5)
    section(364,'HIP 109601 with the earlier Hipparcos position')
    rows=[]
    for k,label in [('dr4','Gaia alone'),('formal','Add Hipparcos, formal errors'),
                    ('joint','Add 0.05 mas/yr per axis'),('broad','Add 0.10 mas/yr per axis')]:
        r=get('baseline_stars',hip_id='109601',variant=k)
        rows.append([label,integer(r['period']),fmt(r['au']),fmt(r['au_lo'])+' to '+fmt(r['au_hi']),
                     pct(r['p_wide'])])
    table(394,[51,264,341,448,543],['Error assumption','Days','Axis (au)','68% range (au)','Wide fraction'],rows,bold=2,step=22,fs=10.05)
    body(508,'Each row uses a single dark companion and a log-uniform period and mass prior. The fraction is the probability of both 5–20 Jupiter masses and 5–20 au under that model. The frame uncertainty is illustrative. We use the calibrated position difference and the actual Hipparcos scan geometry.',552,10.6,14.)
    section(582,'Effect on the period peak of the entire sample')
    rows=[]
    for k,label in [('target','Original'),('survey','Nearby')]:
        a,b=[get('baseline_scaling',case=k,variant=v) for v in ('dr4','joint')]
        rows.append([label,b['matched']+' of '+b['stars'],fmt(a['ratio'],3),fmt(b['ratio'],3),
                     fmt(b['ratio_lo'],3)+' to '+fmt(b['ratio_hi'],3)])
    table(612,[51,233,330,421,543],['Sample','With Hipparcos','Gaia ratio','Updated','95% range'],rows,step=20)
    body(679,'We draw from the physical period distribution for every star and resample hosts. The reference update uses the earlier position on the matched stars only. The two samples have 57 distinct Hipparcos matches.',709,10.6,14.)
    note(717,63,'The wide population remains largely untested',
         'Of 5,426 nearby trials beyond 5 au, none passed with an accurate period under either noise recipe. The trial ceiling of 8,000 days reaches less than 8.8 au.')
    c.showPage()


def page_gilbert():
    import math
    page(16,'Planet classes','Do the two planet classes differ?',
         'The 252 classifications from Gilbert et al. all match the GOLD list. We find 169 OpenOrbit solutions, including 157 without warnings. Neither class shows a clear excess near the reference line.',
         [('Gilbert et al.',GI),('Electronic tables','https://arxiv.org/src/2612.37650v1'),('OpenOrbit',OO)])
    section(174,'Systems between 5 and 20 Jupiter masses')
    rows=[]
    for k,title in [('G','Giant'),('S','Super-giant'),('all','Combined')]:
        r=get('gilbert_periods',paper_type=k,periods='gold')
        rows.append([title,r['n'],r['central'],fmt(r['expected'],1),
                     r['lower']+' to '+r['upper'],r['n_high']])
    table(204,[51,196,265,346,435,543],['Type','Stars','Central','Expected','95% range','Host at least 1'],rows,
          step=21,bold=2)
    body(291,'Use the authors’ classes and median companion masses with GOLD periods and working-list host masses. The expected count within ±0.075 dex comes from shuffling periods within class and distance group. Five hosts reach one solar mass, too few for the high-to-low test by class.',327,10.65,14.)
    body(351,'Among the 102 systems with unflagged OpenOrbit fits in this comparison, the central count is 57 using either set of periods. The two fits use overlapping astrometry.',385,10.65,14.)
    section(410,'Two ways to describe the mean eccentricity')
    txt(L,430,'Eccentricity',9.4,B,GREY)
    xx=lambda m:84+448*math.log(m/2.)/math.log(15.)
    yy=lambda e:599-(e-.32)*144/.22
    for v in [.35,.40,.45,.50]:
        y=yy(v)
        line(84,y,532,y)
        txt(75,y+3,fmt(v),9.3,F,GREY,'right')
    line(84,599,532,599)
    for m in [2,3,5,7,10,15,20,30]:
        x=xx(m)
        line(x,599,x,603,GREY)
        txt(x,617,str(m),9.3,F,GREY,'mid')
    txt(310,636,'Companion mass (Jupiter masses, log scale)',9.4,B,GREY,'mid')
    for name,scale,col,x,label in [('mass',1.,INK,123,'Companion mass'),
            ('ratio',1047.35*.71,TEAL,248,'Ratio, 0.71 solar mass'),
            ('ratio',1047.35*1.17,WARM,401,'Ratio, 1.17 solar masses')]:
        with (HERE/'inputs/gilbert'/(name+'.tsv')).open(encoding='utf8') as src:
            rows=list(csv.DictReader(src,delimiter='\t'))
        last=None
        for r in rows:
            lo,hi=max(2.,float(r['low'])*scale),min(30.,float(r['high'])*scale)
            if hi<=lo:
                continue
            y=yy(float(r['mean']))
            if last is not None:
                line(xx(lo),last,xx(lo),y,col,1.6)
            line(xx(lo),y,xx(hi),y,col,1.6)
            last=y
        line(x,427,x+14,427,col,2.)
        txt(x+19,430,label,8.6,B,col)
    body(657,'We use the medians of the published mean eccentricities. Table 3 groups by companion mass. Table 4 groups by companion-to-host mass ratio. The latter maps to different companion masses for different hosts. The colours show two illustrative host masses.',692,10.6,14.)
    note(710,68,'Sensitivity to eccentricity',
         'We applied the reported means to two distributions and reweighted the simulated and observed orbits (page 21). The source archive lacks the authors’ individual orbit samples.')
    c.showPage()


def page_velocity():
    vdoc=ESAD+'Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html'
    page(15,'Spectroscopic checks','Can the stellar velocities test these orbits?',
         'Gaia measured usable velocities for 607 of 609 distinct hosts. The expected orbital speeds are generally too small to test a planetary interpretation, but some systems have much larger residuals.',
         [('RVS flags',vdoc),('Double lines','https://gaia.aip.de/metadata/gaiadr4/rvs_epoch_parameters_double/'),
          ('Sartoretti et al.','https://arxiv.org/pdf/2612.04042')])
    section(174,'Typical signal and measurement uncertainty')
    rows=[]
    for k,label in [('target','Original'),('survey','Nearby')]:
        r=get('velocity_summary',case=k,setting='reference',group='all')
        rows.append([label,r['enough']+' of '+r['stars'],r['median_visits'],fmt(r['median_semi']),
                     fmt(r['median_error']),r['discrepant']])
    table(204,[51,204,263,350,436,543],['Sample','Tested','Visits','Amplitude','Visit error','Discrepant'],rows)
    body(284,'We group 24,149 valid measurements after outlier cuts into visits spanning up to four days. We require six visits and add 0.30 km/s per visit to the formal errors in quadrature. The table gives medians. Velocity semi-amplitudes and errors are in km/s.',321,10.8,14.)
    body(344,'Each astrometric draw predicts a velocity curve for each of two possible orientations. We allow an arbitrary velocity offset. A discrepancy persists even at the best orientation and sampled orbit after omitting the worst visit. The diagnostic threshold is a chi-square upper tail of 0.05 divided by 609.',389,10.8,14.)
    section(416,'High-to-low period ratio after exclusions')
    rows=[]
    for key,label in [('no_spectral_pair','Exclude spectral pairs'),
                      ('reference','Exclude either flag'),
                      ('high','Allow a 1 km/s error floor'),
                      ('adequate_visits','Six visits, no flags'),
                      ('unadjusted_rvs','Also omit corrected velocities')]:
        a=[]
        for k in ('target','survey'):
            r=get('velocity_omissions',case=key,design=k)
            a+=[r['n'],fmt(r['ratio'],3)]
        rows.append([label,*a])
    table(446,[51,277,351,465,543],['Diagnostic','Original stars','Ratio','Nearby stars','Ratio'],rows,step=21,bold=1)
    body(582,'Gaia reports two sets of spectral lines on 48 transits for one nearby star and 29 for another. Their median velocity separations are 27.8 and 113.0 km/s. Neither belongs to the original 461. The last row excludes stars with an astrometric motion correction in the spectra.',618,10.65,14.)
    body(646,'For fixed membership we reweight the physical orbits where the velocity calculation is stable and passes both checks. The peak ratio changes from 1.043 to 1.044 in the original sample and from 0.964 to 0.965 nearby.',681,10.65,14.)
    note(699,77,'Eleven distinct systems merit closer inspection',
         'One velocity discrepancy is shared between samples. Other companions, blends and measurement errors can all produce large residuals. The twelve entries in velocity_review.tsv give source IDs and the results in each sample.')
    c.showPage()


def page_response():
    page(8,'Injection and recovery','Orbits outside the line are easy to miss',
         'On the 461 actual observing schedules, the chance of selecting a companion and measuring its period within 5% falls sharply with host mass. This effect is strongest outside the nominal line.',
         [('El-Badry et al.',OO),('Orbit fitter',GM),('Gaia transits',EPOCHS)])
    section(174,'Successful recovery of orbits with true masses of 5–20 Jupiter masses')
    for x,key,col in [(47,'Central band',TEAL),(168,'Outer band',WARM)]:
        rect(x,190,11,9,col)
        txt(x+15,198,key,9.5,B,col)
    txt(R,198,'Synthetic noise on each measured schedule',9.4,F,GREY,'right')
    xx=lambda value:176+5.*value
    for i in range(0,71,10):
        x=xx(i)
        line(x,218,x,370)
        txt(x,386,str(i)+'%',9.1,F,GREY,'mid')
    for i,(g,label) in enumerate(GROUPS):
        y=245+i*49
        txt(49,y+1,label,11,B)
        if i==0:
            txt(49,222,'Solar masses',9,B,GREY)
        for key,dy,col in [('centre',-15,TEAL),('outer',2,WARM)]:
            r=get('loss_steps',design='target',noise='synthetic',group=g,band=key)
            v=100*float(r['hit_rate'])
            rect(176,y+dy,5*v,12,col)
            txt(xx(v)+6,y+dy+10,pct(r['hit_rate'],2 if v<1 else 1),9.8,B,col)
    body(411,'We injected signals from 100 to 8,000 days and fitted them blindly with OpenOrbit. Success requires zero warnings, a fitted mass in the selected interval and an accurate period. Percentages weight the log period and mass area represented by each trial.',445,10.8,14.)
    section(477,'Where the 728 outer trials on the highest-mass stars went')
    rows=[]
    for name,title in [('synthetic','Synthetic'),('residual','Resampled visits')]:
        r=get('loss_steps',design='target',noise=name,group='high',band='outer')
        rows.append([title,r['accepted'],r['selected'],r['centre'],r['matched'],r['hits']])
    table(507,[51,211,284,365,450,543],['Noise','In catalogue','Selected','Fit central','Fit outer','Period ±5%'],rows,step=22)
    body(577,'These are counts before weighting. The last three columns concern the selected systems. A true outer orbit can be fitted inside the central band. With measured residuals we recover accurate periods for 25.3%, 7.0% and 0.64% of outer signals across increasing host mass.',623,10.8,14.)
    body(651,'The centre covers ±0.075 dex about the reference radius and the outer band spans +0.075 to +0.225 dex. In a separate comparison with equal weight per host, the high-mass outer recovery is 0.53% with synthetic noise and 0.56% with resampled visits.',688,10.6,14.)
    note(705,71,'The observed decline alone cannot establish a physical edge',
         'These 177,024 evaluations include injected observations and paired controls. The experiment conditions on already detected hosts. Page 17 uses stars drawn from the nearby parent list.')
    c.showPage()


def page_power():
    page(10,'Detecting a moving peak','Can we recover a known mass trend?',
         'In tests on new sky regions, a fivefold peak on the linear snow line usually registers. The search identifies the correct slope much less often for a twofold peak.',
         [('OpenOrbit',OO),('Orbit search',GM),('Candidate list',DOC+'gold/snowline')])
    section(171,'A blind search on the 461 original observing schedules')
    body(192,'We fit 4,036 models to nine period bins, holding counts fixed within each mass group and each half of its sensitivity range. Training, calibration and testing use separate orbit draws. Each row uses 4,096 mock catalogues per input law. The sky tests also separate the training and test stars.',244,10.8,14.4)
    designs=[('target_matched','New draws'),('target_sky_a','Train A, test B'),('target_sky_b','Train B, test A'),('target_residual','Visit residuals')]
    rows=[]
    for key,label in designs:
        data=[r for r in read('power') if r['experiment']==key and r['scale']=='1']
        w=max(float(r['linear_rate']) for r in data if r['true_family'] in ('smooth','period','radius') and r['prior']=='standard' and 'only' not in r['truth'])
        a,b=[get('power',experiment=key,truth='linear_x'+n,scale=1) for n in ('2','5')]
        rows.append([label,pct(w),pct(a['linear_rate']),pct(b['linear_rate']),
                     pct(a['exact_linear_and_significant']),pct(b['exact_linear_and_significant'])])
    table(265,[51,217,298,366,455,543],['Test','False alarm','Linear 2×','Linear 5×','Exact 2×','Exact 5×'],rows)
    body(389,'Linear columns test the linear law against smooth, fixed-period and fixed-radius alternatives. False alarm is the largest rate across ten such inputs. Exact requires a second test for any moving peak to pass and the winning exponent to equal one. A and B each comprise six base sky cells.',436,10.8,14.4)
    section(472,'Scores for the observed detections')
    rows=[]
    for key,label in [('target_matched','Synthetic noise'),('target_residual','Visit residuals')]:
        r=get('adequacy',experiment=key,sample='validation')
        rows.append([label,*[fmt(r[k])+' / '+fmt(r[k+'_cut']) for k in ('feature','linear','moving')],fmt(r['tail'],3)])
    table(504,[51,258,356,452,543],['Response','Any peak','Linear','Moving','Fit tail'],rows)
    body(583,'Each pair gives the positive gain in twice the log likelihood and the nominal 95% simulation threshold. Any peak competes with four smooth shapes. The other tests compare with all stationary alternatives. Fit tail is the fraction of held-out simulations with at least the observed lack of fit, after refitting.',635,10.8,14.4)
    body(664,'With synthetic noise the best exponent is 2/3. Its advantage over fixed period is just 2.19. The best linear fit trails fixed period, so its positive gain is zero.',692,10.8,14.4)
    note(704,71,'Evidence for a concentration does not locate its physical origin',
         'The moving scores stay below threshold. A declining smooth population triggered the linear test 26% of the time in the first split. Page 11 checks sensitivity to calibration and to shared period selection.')
    c.showPage()

def page_predictions():
    page(9,'Simulated detections','Selection shrinks the expected shift',
         'Even if every planet belongs to a concentration on the linear snow line, selection reduces the predicted high-to-low period ratio from about 1.58 to 1.32 on these schedules.',
         [('OpenOrbit',OO),('Orbit fitter',GM),('Original study',DOC+'gold/snowline')])
    section(174,'High-to-low ratio of the fitted period modes')
    inputs=[('flat','Smooth in log period'),('period_1400_x2','Fixed 1,400 days, 2×'),('radius_x2','Fixed 2.7 au, 2×'),('linear_x2','Linear radius, 2×'),('linear_x5','Linear radius, 5×'),('linear_peak_only','Linear peak alone')]
    key='target_matched'
    vals=[get('peak_recovery',experiment=key,truth=k) for k,_ in inputs]
    obs=get('@mode_ratios',sample='oo_5_20',width_dex='0.075',quantity='period_days')
    xx=lambda v:189+302*(float(v)-.6)/1.2
    for tick in [.6,.8,1,1.2,1.4,1.6,1.8]:
        x=xx(tick)
        line(x,193,x,397,TEAL if tick==1 else RULE,.95 if tick==1 else .6)
        txt(x,412,fmt(tick,1),9.2,F,GREY,'mid')
    txt(542,193,'Ratio',9.5,B,GREY,'right')
    labels=['Observed']+[a for _,a in inputs]
    for i,r in enumerate([dict(ratio=obs['high_over_low'],ratio_lo=obs['lo'],ratio_hi=obs['hi']),*vals]):
        y=207+29*i
        color=TEAL if not i else WARM if i>=4 else BLUE
        txt(46,y+4,labels[i],10.4,B if i==0 else F,color)
        x1,x2=xx(r['ratio_lo']),xx(r['ratio_hi'])
        assert 174<=x1<=x2<=505
        line(x1,y,x2,y,color,1.5)
        for x in (x1,x2):
            line(x,y-3,x,y+3,color,1.15)
        dot(xx(r['ratio']),y,3.7,color)
        txt(542,y+4,fmt(r['ratio'],3),10.5,B,color,'right')
    body(439,'The observed interval resamples hosts. The other intervals span the central 95% of 4,096 simulated catalogues at the observed counts by mass and sensitivity. Dots mark the ratios of the ensemble modes. A ratio of one means equal peak periods. The simulations use synthetic noise.',487,10.8,14.4)
    section(511,'Predicted modes after the same detection cuts, in days')
    rows=[]
    for k,label in inputs:
        a=[get('peak_predictions',experiment=key,truth=k,group=g) for g,_ in GROUPS]
        drift=get('simulated_drift',experiment=key,truth=k)
        rows.append([label,*[integer(r['mode']) for r in a],fmt(drift['alpha'],3)])
    table(541,[51,259,345,429,543],['Injected law','Low','Middle','High','Fitted exponent'],rows,3,step=19.8)
    note(688,87,'Why an apparent exponent can be misleading',
         'A twofold input doubles the local density above a smooth background at the peak, with a Gaussian width of 0.075 dex in radius. Its true exponent of one appears as 0.57. The measured 0.355 is closer to a common period, but model comparison requires the full period distributions.')
    c.showPage()

def page_margins():
    page(11,'Sensitivity to calibration','How strong a peak still fits?',
         'On the original candidates, a twofold peak on the nominal line remains plausible. A fivefold peak produces more mass dependence than the data show. The threefold case depends on the assumptions.',
         [('OpenOrbit',OO),('Mass trend',CH),('Orbit fitter',GM)])
    section(176,'Holding the fitted period histogram fixed')
    body(198,'Within each sensitivity half we fix the number of detections in each period bin and each stellar group. This removes any factor that weights a period bin equally for every stellar group. It also removes our ability to test a peak common to all groups. Mass-dependent biases can remain.',245,10.75,14.4)
    rows=[]
    labels=[('target_matched','Synthetic noise'),('target_sky_a','Train A, test B'),('target_sky_b','Train B, test A'),('target_knee','Fewer heavy planets'),('target_residual','Visit residuals')]
    for key,label in labels:
        z=[get('compatibility',experiment=key,height=j) for j in [2,3,5]]
        rows.append([label,*[fmt(a['observed'],1)+' / '+fmt(a['critical'],1) for a in z],pct(z[2]['max_null_error'])])
    table(274,[51,245,351,457,543],['Assumption','Twofold','Threefold','Fivefold','Error at 5×'],rows,0,22.5)
    body(421,'Each entry pairs the loss in twice the log likelihood from imposing a specific linear peak with its simulated threshold. Larger losses indicate worse agreement. Error is the largest false rejection rate across four smooth backgrounds when a fivefold peak is present.',468,10.8,14.4)
    body(489,'Here the centre is 2.7 au at one solar mass and the width is 0.075 dex in radius. We optimized over four smooth backgrounds. These are pointwise model checks. They do not define a simultaneous confidence interval on peak strength.',542,10.8,14.4)
    section(568,'Calibration uncertainty matters')
    body(591,'In the broader search on page 10, the observed gain for a linear peak was zero for all six assignments of simulation blocks to training, calibration and testing. Across assignments, the worst false-alarm rate ranged from 0.5% to 26.0%.',640,10.8,14.4)
    body(658,'A stricter threshold using separate blocks and random reweighting of entire schedules or individual orbits lowered the worst rate from 26.0% to 12.4%. Power for a twofold enhancement fell from 70% to 54%.',692,10.8,14.4)
    note(707,68,'A preference for the linear law would require reliable calibration',
         'With both histograms fixed, its observed gain is 1.34 versus a threshold of 2.94. The sky tests detect only about one in five twofold peaks. The data allow a modest moving component.')
    c.showPage()

def page_counted():
    page(17,'Nearby injection tests','The outer loss persists on nearby stars',
         'At one solar mass and above, only 0.18% of outer signals yielded a selected orbit within 5% of the true period under synthetic noise. Adding signals directly to real measurements also gave less than 1%.',
         [('OpenOrbit §9',OO),('Gaia epochs',EPOCHS),('AIP archive',AIP)])
    section(174,'Selection and period accuracy among all eligible stars')
    body(195,'We drew 128 stars per combination of stellar group, distance range and sky half. We kept all 1,536 schedules. The 65 short or empty series contribute zero recoveries. Each draw represents the stars in its cell and a known area in log mass and log period.',239,10.8,14.3)
    rows=[]
    for key,label in GROUPS:
        a,b=[get('volume_efficiency',noise='synthetic',companion='planets',group=key,band=z)
             for z in ('centre','outer')]
        r=get('volume_efficiency_bootstrap',noise='synthetic',group=key,metric='p5')
        rows.append([label,pct(a['p_correct_P']),pct(b['p_selected'],2),pct(b['p_correct_P'],2),
                     pct(r['outer_lo'],2)+' to '+pct(r['outer_hi'],2)])
    table(267,[51,207,316,405,543],['Solar masses','Centre accurate','Outer selected','Outer accurate','Outer 95% range'],rows,2)
    body(367,'We used the same true and fitted 5–20 Jupiter-mass cuts as on page 8. The ranges resample stars in each of the twelve cells 4,096 times. With resampled visit residuals the outer accuracies are 19.2%, 4.4% and 0.26%.',412,10.8,14.3)
    body(433,'In the high group, 159 of 2,153 outer trials with synthetic noise passed the cuts. Of these, 111 landed in the central band and 16 had an accurate period. These counts precede weighting.',475,10.8,14.3)
    section(498,'Adding orbits directly to the measured data')
    rows=[]
    for key,label in GROUPS:
        a,b,d=[get('intact_efficiency',group=key,noise=n,band='outer') for n in ('synthetic','residual','intact')]
        rows.append([label,integer(d['n']),*[pct(t['p_accurate'],2) for t in (a,b,d)]])
    table(527,[51,206,315,416,543],['Solar masses','Outer trials','Synthetic','Residuals','Unaltered data'],rows,bold=2,step=21.5)
    body(620,'These three columns measure accurate outer recovery on the same orbits around 1,323 stars with enough data and no OpenOrbit entry. In the last column the synthetic orbit is the only addition to the measured series. This subset conditions on non-detection.',671,10.8,14.3)
    note(694,80,'A separate numerical check',
         'Restoring the measured proper motions in 23,184 matched refits changed just eight catalogue admission decisions. Among the orbits selected in both versions, no period shifted by more than 5%. This check uses both stellar samples.')
    c.showPage()

def page_counts():
    page(19,'Nearby model comparison','A common peak can fill the central band',
         'The nearby detections concentrate more than a log-flat population predicts. An enhancement fixed at 1,400 days can reproduce the counts near the nominal line without moving with stellar mass.',
         [('OpenOrbit',OO),('Gaia epochs',EPOCHS),('Survey data',AIP)])
    section(172,'Central counts after selection')
    rows=[]
    models=[('flat','Uniform in log period'),('period_1400_x5','Fixed 1,400 days, 5×'),
            ('linear_x2','Linear radius, 2×'),('linear_x5','Linear radius, 5×')]
    rows.append(['Observed',*[get('volume_census',case='primary',group=g)['centre'] for g,_ in GROUPS]])
    for law,title in models:
        entries=[]
        for g,_ in GROUPS:
            a=get('local_prediction',case='survey',noise='synthetic',group=g,law=law,metric='centre')
            entries.append(fmt(a['predicted'],0)+' ('+a['lo']+' to '+a['hi']+')')
        rows.append([title,*entries])
    table(203,[51,318,430,543],['Input','Low','Middle','High'],rows,bold=0,step=22.5)
    body(350,'We simulated catalogues with the same 181, 150 and 117 detections, using synthetic noise. Each row gives expected counts and central 95% ranges from 8,192 draws that also reweight whole schedules. The central band follows the nominal radius in every row.',400,10.8,14.4)
    section(430,'Does the trend have to move?')
    body(453,'For the full period histogram the gain for a linear peak is 0.11 versus a threshold of 3.30. With resampled residuals it is zero versus 5.26. The sky tests recover the correct exponent and detect movement in 23% to 32% of twofold cases and 86% to 91% of fivefold cases.',504,10.8,14.4)
    rows=[]
    for name,label in [('survey_distance','Synthetic noise'),('survey_distance_residual','Visit residuals')]:
        cases=[get('volume_compatibility',experiment=name,height=n) for n in (1,2,3,5)]
        rows.append([label,*[fmt(r['observed'],1)+' / '+fmt(r['critical'],1) for r in cases]])
    table(536,[51,251,348,444,543],['Period totals fixed','Smooth','Twofold','Threefold','Fivefold'],rows)
    body(612,'The table gives loss and threshold for each imposed model. Holding the period totals fixed within two distance ranges removes the common peak. A smooth law and a twofold linear peak both remain compatible. A threefold or fivefold linear peak fails both checks at the reference width.',667,10.8,14.4)
    note(695,80,'The smooth background changes the comparison',
         'On a strictly log-flat background a twofold linear peak predicts a ratio of 1.159. Only 8 of 4,096 synthetic catalogues have a ratio as low as observed. The tests above allow four background shapes and can cancel a shared period bias. Page 22 varies the assumed width and contamination.')
    c.showPage()

def page_time():
    page(18,'Matched periods','Why stellar mass affects recovery',
         'The three nearby groups have similar time coverage. At higher stellar mass, the nominal line shifts to longer periods. The survey then sees less of each orbit.',
         [('Gaia transits',EPOCHS),('OpenOrbit',OO),('AIP archive',AIP)])
    section(173,'Accurate recoveries at the same injected periods')
    colors=[TEAL,BLUE,WARM]
    for j,(_,label) in enumerate(GROUPS):
        x=56+165*j
        rect(x,190,12,8,colors[j])
        txt(x+18,198,label+' solar masses',9.4,B,colors[j])
    ypos=lambda v:376-148*float(v)/.6
    for j in range(4):
        p=j*.2
        y=ypos(p)
        line(86,y,543,y)
        txt(77,y+3,pct(p,0),9.3,F,GREY,'right')
    periods=[800,1000,1200,1400,1600,1800,2100]
    def rate(key,model,b):
        return get('time_window',case='survey',group=key,noise='synthetic',distance='all',model=model,band=b)
    for i,(a,b) in enumerate(zip(periods[:-1],periods[1:])):
        x=124.+76.*i
        txt(x,392,str(a)+'–'+str(b),9.45,B,GREY,'mid')
        for j,(key,_) in enumerate(GROUPS):
            r=rate(key,'days',str(a)+'-'+str(b))
            y=ypos(r['p_accurate'])
            xp=x+16*(j-1)
            rect(xp-6.5,y,13,376-y,colors[j])
            txt(xp,y-5,pct(r['p_accurate'],0)[:-1],8.95,B,colors[j],'mid')
    txt(313,413,'True period in days',9.7,B,GREY,'mid')
    body(442,'Values are percentages for true companions of 5–20 Jupiter masses under synthetic noise. They require a selected orbit and a period within 5% of the input. The decline at long periods affects every group.',482,10.8,14.3)
    section(505,'Comparing the same schedules in two outer windows')
    rows=[]
    for key,label in GROUPS:
        span=get('schedule_duration',case='survey',group=key,distance='all')
        a,b=[rate(key,t,'outer') for t in ('linear','days1400')]
        rows.append([label,integer(span['days50']),pct(a['p_coverage']),pct(a['p_accurate'],2),
                     pct(b['p_accurate'],2)])
    table(536,[51,209,317,419,543],['Solar masses','Span (days)','Full period','Moving band','Fixed band'],rows,2)
    body(635,'Span is the median time between first and last transits on stars with at least thirteen visits. Full period is the weighted share of moving-band trials covered for at least one revolution. The last two columns give accurate recovery in that band and at 1,814 to 3,045 days for every mass.',683,10.8,14.3)
    note(697,79,'The period change explains part of the decline',
         'In the highest group the fixed band raises recovery by 1.45 percentage points (95% range 1.07 to 1.88). Differences with host mass persist at fixed periods. Distance, signal amplitude, brightness and uncertainty still vary.')
    c.showPage()

def page_joint():
    page(20,'Counts and orbit shapes','Do non-detections change the result?',
         'With the entire nearby census in the model, a linear peak has no advantage in either noise experiment. A smooth model predicts the held-out sky better than each of the peak families tested.',
         [('OpenOrbit',OO),('Gaia epochs',EPOCHS),('Gaia NSS',NSS)])
    section(175,'One outcome for each of 339,385 eligible stars')
    body(197,'A star contributes either a non-selection or one of 28 outcomes in fitted period, companion mass and eccentricity. We allowed 176 population shapes, one companion fraction per stellar group and a near-twin fraction of zero, 0.1% or 0.5% of eligible stars. Each star enters once.',244,10.8,14.4)
    rows=[]
    for noise,label in [('synthetic','Synthetic noise'),('residual','Visit residuals')]:
        a=get('volume_joint_adequacy',noise=noise,sample='validation')
        rows.append([label,integer(a['predicted_selected']),fmt(a['feature'])+' / '+fmt(a['feature_cut']),
                     fmt(a['linear'])+' / '+fmt(a['linear_cut']),fmt(a['moving'])+' / '+fmt(a['moving_cut']),fmt(a['tail'],3)])
    table(273,[51,200,302,399,491,543],['Noise','Predicted','Any peak','Linear','Moving','Tail'],rows,step=22,fs=10.)
    body(350,'The selected count is 448. Predictions use new injections at the best model. Each pair gives the score and threshold from 1,024 mock surveys per setting. Tail measures model fit as on page 10. The worst false-alarm rate of the linear test was 3.8% for synthetic noise and 0.1% for visit residuals.',402,10.75,14.4)
    section(434,'Prediction on withheld sky regions')
    rows=[]
    for noise,label in [('synthetic','Synthetic noise'),('residual','Visit residuals')]:
        def value(k):
            a=[float(r['test_logp']) for r in read('volume_joint_holdouts')
               if r['noise']==noise and r['axis']=='sky' and r['comparison']==k]
            assert len(a)==2
            return sum(a)
        rows.append([label,*[fmt(value(k)-value('smooth')) for k in ('period','radius','linear','moving')]])
    table(466,[51,261,357,445,543],
          ['Noise','Fixed period','Fixed radius','Linear','Any moving'],rows)
    body(542,'We chose a model and rates on one sky half, then scored the other, in both directions. Each entry sums the held-out log score minus that of the best smooth family chosen during training. Negative values favour smooth. The full search across any moving slope uses its own training winner.',589,10.8,14.4)
    body(613,'The search has limited power. Under synthetic noise it detects 66% of twofold linear inputs with uniform eccentricity and no twins. That falls to 19% with an alternate mass and eccentricity law and 0.5% near twins. For fivefold inputs the corresponding rates are 99.8% and 71%.',678,10.8,14.4)
    note(690,85,'Even the twin fraction is uncertain',
         'At 0.5% of eligible stars, simulated near twins alone could contribute about 123 of 181 detections in the lowest mass group under synthetic noise. This scenario assumes a narrow range of stellar mass ratios and a particular brightness law. It is a sensitivity test.')
    c.showPage()

def page_physical():
    page(21,'Individual astrometry','Fitting the individual orbits',
         'When each system contributes its own astrometry, the result depends on which stars enter the analysis. A linear peak predicts the original detections better in this test. It loses that advantage in the nearby census.',
         [('Gaia transits',EPOCHS),('OpenOrbit',OO),('Gilbert et al.',GI)])
    section(173,'Predicting one sky half from the other')
    body(195,'We integrate over possible orbits of each of the 609 distinct stars. We use the same 176 population shapes as on page 20. The original analysis conditions on selection. The nearby one includes non-detections. The two samples share 300 hosts.',238,10.8,14.35)
    rows=[]
    for case,label in [('target','Original'),('survey','Nearby')]:
        for noise,title in [('synthetic','synthetic'),('residual','residuals')]:
            def value(k):
                a=get('physical_predict',case=case,noise=noise,method='combined',
                      empty=case=='survey',test='sky',comparison=k)
                return fmt(a['delta_log_score'])
            rows.append([label+', '+title,*[value(k) for k in ('smooth','period','radius','linear','moving')]])
    table(263,[51,224,298,379,447,543],
          ['Sample and noise','Smooth','Period','Radius','Linear','Any moving'],rows,step=21)
    body(378,'Values are differences in total log score over the two held-out halves. Here zero is the best of smooth, fixed period and fixed radius chosen on the training half. Positive values favour the column. When we hold out one mass group at a time and assume a common companion rate, the nearby linear losses increase to 36.4 and 39.6.',430,10.75,14.3)
    section(461,'Holding the peak position and strength to specific values')
    body(483,'Compare the nominal linear line with 1,400 days, at equal strength and width of 0.075 dex. We use a log-flat background and nine choices for eccentricity, including the means on page 16. The table shows the range of held-out score differences across these choices.',529,10.75,14.3)
    rows=[]
    for case,label in [('target','Original'),('survey','Nearby')]:
        for noise,title in [('synthetic','synthetic'),('residual','residuals')]:
            def diff(h):
                key='vs_period_x'+h
                d={}
                for r in read('gilbert_models'):
                    if (r['case']==case and r['noise']==noise and r['holdout']!='-1' and
                        r['law']=='nominal_x'+h):
                        d.setdefault(r['variant'],[]).append(float(r[key]))
                assert len(d)==9 and all(len(v)==2 for v in d.values())
                v=[sum(x) for x in d.values()]
                return fmt(min(v))+' to '+fmt(max(v))
            rows.append([label+', '+title,diff('2'),diff('5')])
    table(553,[51,374,543],['Sample and noise','Twofold','Fivefold'],rows,step=20.5)
    body(661,'All differences favour 1,400 days. Other models can do better. A rising smooth law wins 14 of the 18 nearby comparisons among the ten fixed alternatives. These scores have no significance threshold.',697,10.6,14.1)
    note(710,67,'Checking the numerical integrations',
         'Two runs used 8,192 trial orbits each. We repeated 22 stars at 65,536 trials per run. The smallest effective dark-companion sample was 328. A distant period solution could still be missed.')
    c.showPage()



def page_breakdown():
    page(22,'Predictive checks','What drives the difference in scores?',
         'The counts alone give little preference either way. In the nearby census the linear peak loses most of its predictive score on the astrometry of the detected systems.',
         [('OpenOrbit',OO),('Gaia transits',EPOCHS),('Orbit fitter',GM)])
    section(172,'Two contributions to the linear score for the same nearby stars')
    noise=[('synthetic','Synthetic noise'),('residual','Visit residuals')]
    rows=[]
    for key,label in noise:
        a=[get('score_parts',noise=key,comparison='linear',term=field) for field in ('counts','conditional','total')]
        rows.append([label,*[fmt(r['observed']) for r in a],pct(a[2]['above'])])
    table(202,[51,238,330,416,543],['Noise','Counts','Orbits','Total','Total above zero'],rows,step=22)
    body(277,'We kept the jointly fitted rates and population shapes fixed for each prediction. The count score tests how many stars passed selection. The orbit score tests the 448 detections given those counts. Their sum gives the linear score difference from page 21. Rounding can affect the last digit.',323,10.75,14.3)
    section(352,'Does the result depend on the stars drawn for injections?')
    xx=lambda a:203+(float(a)+36)*6.38
    for v in [-35,-30,-25,-20,-15,-10,-5,0,5,10,15]:
        x=xx(v)
        line(x,377,x,568,INK if v==0 else RULE,1.1 if v==0 else .55)
        txt(x,584,fmt(v,0),9.2,F,GREY,'mid')
    for i,(key,label) in enumerate(noise):
        col=TEAL if i==0 else BLUE
        for j,(name,title) in enumerate([('smooth','Smooth'),('period','Fixed period'),('radius','Fixed radius'),
                                         ('linear','Linear'),('moving','Any moving'),('quadratic','Quadratic')]):
            y=388+32*j+i*10
            r=get('score_parts',noise=key,comparison=name,term='total')
            if not i:
                txt(50,y+8,title,10.4,B if name=='linear' else F)
            x1,x2=xx(r['lo']),xx(r['hi'])
            assert 193<=x1<=x2<551
            line(x1,y,x2,y,col,1.4)
            for x in (x1,x2):
                line(x,y-2.8,x,y+2.8,col,1.05)
            dot(xx(r['observed']),y,3.15,col)
        x=50+102*i
        line(x,368,x+12,368,col,1.6)
        txt(x+16,371,label,8.6,B,col)
    txt(370,605,'Held-out log score relative to the stationary model',9.7,B,GREY,'mid')
    body(628,'Dots use all observing schedules. Bars span 95% of 1,024 resamples of entire stars within the twelve survey cells. We refit in both directions each time. The last column above gives the fraction favouring the linear model. These ranges isolate uncertainty in the simulation library. They keep the real catalogue fixed.',680,10.8,14.35)
    note(699,78,'Refitting with the numbers of detections held fixed',
         'On the same nearby stars we also fitted the original mixture model, using fractions of detected twins. The linear score difference changes to +0.21 under synthetic noise and −11.96 with visit residuals. The original positive results on page 21 depend on which stars enter the analysis.')
    c.showPage()


def page_stress():
    page(23,'Sensitivity','Does the assumed width matter?',
         'The nearby sample consistently disfavors a narrow fivefold concentration on the nominal line. A broad feature can be harder to distinguish from a smooth population. A twofold peak usually passes this test.',
         [('OpenOrbit',OO),('Gilbert et al.',GI),('Orbit fitter',GM)])
    section(171,'How often the proposed peak misses the observed period pattern')
    data=read('peak_stress')
    rows=[]
    for height in (2,5):
        for width in (.045,.075,.12):
            fields=[str(height)+' times',fmt(width,3)]
            for case,n in [('target',16),('survey',14)]:
                a=[r for r in data if r['case']==case and float(r['height'])==height and float(r['width'])==width]
                if len(a)!=n:
                    raise ValueError('Incomplete set of widths')
                cross=sum(int(r['crosses']) for r in a)
                agree=sum(int(r['crosses']) and float(r['largest_tail'])<.05 for r in a)
                fields.extend([f'{cross} of {n}',str(agree)])
            rows.append(fields)
    table(203,[51,184,279,355,466,543],['Peak','Width (dex)','Original','Both tests','Nearby','Both tests'],rows,4,21.5)
    body(359,'Each row changes the height and width of a Gaussian peak in log radius. We hold the six detection counts and the period totals fixed. The score compares the proposed peak with the best of 4,036 shapes. Each peak can use any of four background distributions.',407,10.7,14.3)
    body(428,'The first number for each sample counts settings above the simulated cutoff. The second also requires fewer than 5% of validation surveys to fit as poorly under every background. Each role uses 2,048 surveys per background. The settings reuse the same detections and injections.',475,10.7,14.3)
    section(504,'Luminous binaries can weaken the test')
    body(528,'The settings vary noise, eccentricity and the number of nearly equal stars posing as dark companions. In the original list we assign them up to half the detections. Nearby we assign them up to 0.5% of all eligible stars. The latter scenario predicts about 170 to 192 of the 448 detections.',584,10.7,14.3)
    body(603,'At width 0.12 dex the nearby fivefold peak crosses the cutoff in six of six settings without luminous pairs, and in one of six at the highest assumed abundance. These are hypothetical mixtures. Their true abundance remains unknown.',652,10.7,14.3)
    if sum(int(r['crosses']) for r in data if float(r['height'])==2)!=1:
        raise ValueError('Review twofold comparison')
    note(681,94,'Interpretation',
         'Only one of 90 twofold models crossed the cutoff. The worst validation error was 15% at a nominal 5%. For the nearby fivefold peak at 0.075 dex, at most 35 of 2,048 validation surveys fit as poorly in any setting. Across all 840 cases the simultaneous 95% upper bound for this tail is 3.1% under the simulation.')
    c.showPage()


def page_mixture():
    page(24,'Two peaks','Can the two concentrations coexist?',
         'We allowed each stellar group its own mixture. Adding a snow-line component to a common period peak changed the predictive score by less than one unit under either noise model.',
         [('OpenOrbit',OO),('Gaia transits',EPOCHS),('Gilbert et al.',GI)])
    section(172,'A separate amplitude in each stellar mass group')
    body(195,'The reference model combines a smooth population with a peak at 1,400 days. The extra peak follows 2.7 times the stellar mass in solar units, in au. Both peaks have a width of 0.075 dex in log radius. Their strengths can vary independently from zero upwards.',242,10.8,14.35)
    body(257,'We fit the 448 detections and the stars missing the selection together. Each model can choose among four smooth trends and two mass and eccentricity distributions. We also estimate one fraction of near twins shared by the three groups.',301,10.8,14.35)
    section(328,'Change in log score on adding the nominal peak')
    noise=[('synthetic','Synthetic noise'),('residual','Visit residuals')]
    rows=[]
    def score(k,model,which,group='all'):
        return get('~predictions',noise=k,model=model,sample=which,group=group,setting='primary')['total']
    for g,label in GROUPS+[('all','All groups')]:
        rows.append([label,*[fmt(score(k,'period_line',f,g),3) for f in ('whole','held_out') for k,t in noise]])
    table(361,[51,225,324,446,543],['Solar masses','Fit, synthetic','Fit, residuals','Test, synthetic','Test, residuals'],rows,3,22)
    body(478,'The fit uses all 339,385 eligible stars. For the test we predict each half of the sky from the other and add both directions. Positive changes favour the extra component. The apparent improvement in the middle mass bin depends on the noise model.',524,10.8,14.35)
    section(546,'How do other components predict the withheld stars?')
    rows=[]
    for key,desc in [('smooth','Smooth alone'),('line','Smooth and nominal peak'),('period_radius','Reference plus a peak at 2.7 au'),('period_line','Reference plus the nominal peak')]:
        rows.append([desc,*[fmt(score(k,key,'held_out')) for k,t in noise]])
    table(576,[51,396,543],['Relative to smooth plus 1,400 days','Synthetic noise','Visit residuals'],rows,3,21)
    note(684,93,'What the test can establish',
         'The comparison with a peak fixed at 2.7 au changes sign between the noise models. We use the same stars and the same simulated selection throughout. These scores test transfer between sky regions. The small differences give no reliable preference for an additional snow-line component.')
    c.showPage()


def page_mixture_checks():
    page(25,'Resampling','How much does the sample matter?',
         'Removing one detection at a time leaves the two predictions close. Larger changes to the observed sample or to the simulated survey can shift the balance in either direction.',
         [('OpenOrbit',OO),('Gaia transits',EPOCHS),('Orbit fitter',GM)])
    section(173,'A new fit for every resample, in both sky directions')
    noise=[('synthetic','Synthetic noise',TEAL),('residual','Visit residuals',BLUE)]
    parts=[('schedules','Injection schedules'),('stars','Observed stars'),('both','Both samples')]
    for i,(key,label,col) in enumerate(noise):
        x=48+123*i
        line(x,193,x+15,193,col,2.1)
        txt(x+21,196,label,9.2,B,col)
    txt(547,196,'Above zero',9.2,B,GREY,'right')
    xx=lambda v:184+(float(v)+14)*14.25
    for v in range(-14,7,2):
        x=xx(v)
        line(x,212,x,353,INK if v==0 else RULE,1.0 if v==0 else .5)
        txt(x,370,fmt(v,0),9.2,F,GREY,'mid')
    for j,(sample,label) in enumerate(parts):
        y=227+j*50
        txt(49,y+11,label,10.5,B)
        for i,(key,title,col) in enumerate(noise):
            r=get('~stability',sample=sample,noise=key,quantity='total')
            low,mid,high=(xx(r[k]) for k in ('p025','p50','p975'))
            if not xx(-14)<=low<=mid<=high<=xx(6):raise ValueError('Check plot range')
            z=y+i*14
            line(low,z,high,z,col,1.5)
            for x in low,high:
                line(x,z-3,x,z+3,col,1.1)
            dot(mid,z,3.5,col)
            txt(545,z+3,pct(r['positive']),9.6,B,col,'right')
    txt(324,389,'Change in predictive log score on adding the nominal peak',9.5,B,GREY,'mid')
    body(416,'Dots and bars show the median and central 95% of 1,024 resamples. We redraw entire simulation hosts or sample all observed stars including non-detections, separately within each of twelve cells. The right column is the fraction with a higher score for the extra peak.',464,10.8,14.35)
    section(486,'Leaving a single detection out')
    rows=[]
    for key,label,col in noise:
        z=[float(r['omit']) for r in read('~influence') if r['noise']==key]
        if len(z)!=448:raise ValueError('Incomplete leave-one-out analysis')
        rows.append([label,fmt(min(z)),fmt(max(z)),f'{sum(v>0 for v in z)} of 448'])
    table(518,[51,259,389,543],['Noise','Minimum change','Maximum change','Above zero'],rows,step=22)
    body(591,'The table gives the change on adding the component after dropping one star. Each omission changes the training data in one direction and the test data in the other. No single star yields a large advantage for the extra peak.',638,10.8,14.35)
    note(668,108,'Limits on what we can infer',
         'Across both noise models, varying widths, mass and eccentricity laws, twin abundances or numerical orbit draws gave changes from −0.68 to +0.29. The sky halves and simulations informed these checks. The ranges measure sensitivity. They do not set a confidence limit on the abundance of planets forming near the snow line.')
    c.showPage()


def page_sky():
    page(26,'Spatial validation','Does the choice of sky regions matter?',
         'We divided the 12 base sky regions into two sets of six in every possible way. Each division gives one score difference for the whole survey after the two halves take turns as the training set.',
         [('Gaia data',ESAD),('OpenOrbit',OO),('Gilbert et al.',GI)])
    section(175,'Adding a moving component across 462 sky partitions')
    noise=[('synthetic','Synthetic noise',TEAL),('residual','Visit residuals',BLUE)]
    def cell(k,scheme,centre='fixed',weight='design'):
        return get('~sky_summary',noise=k,weight=weight,scheme=scheme,centre=centre,quantity='total')
    points=[]
    for j,(key,label,col) in enumerate(noise):
        x=L+j*213
        line(x,199,x+16,199,col,2)
        a=sorted(float(row['total']) for row in read('~sky_splits')
                 if row['noise']==key and row['weight']=='design')
        if len(a)!=462:raise ValueError('Missing sky partitions')
        txt(x+23,202,label+'   /   '+pct(cell(key,'halves')['positive'])+' positive',9.6,B,col)
        points.append(a)
    low=min(min(v) for v in points)
    high=max(max(v) for v in points)
    step=next(t for t in [.1,.2,.25,.5,1.,2.,2.5,5.,10.] if (high-low)/t<=5.7)
    lo=min(-1,int(low//step))
    hi=max(1,int(-(-high//step)))
    xx=lambda f:88+f*449
    yy=lambda v:222+147*(hi-v/step)/(hi-lo)
    for j in range(lo,hi+1):
        y=yy(j*step)
        line(xx(0),y,xx(1),y,GREY if j==0 else RULE,1.1 if j==0 else .55)
        txt(77,y+3,fmt(j*step,2 if step==.25 else int(step!=int(step))),9,F,GREY,'right')
    for j in [0,25,50,75,100]:
        txt(xx(j/100),388,str(j)+'%',9,F,GREY,'mid')
    for (_,_,col),p in zip(noise,points):
        path=c.beginPath()
        path.moveTo(xx(0),H-yy(p[0]))
        for i,v in enumerate(p[1:],1):
            path.lineTo(xx(i/(len(p)-1)),H-yy(v))
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(1.65)
        c.drawPath(path,stroke=1,fill=0)
    txt(313,408,'Percentile of the change in predictive log score',9.6,B,GREY,'mid')
    body(434,'Each curve sorts the 462 changes separately. Above zero the added snow-line peak predicts better than a smooth distribution plus a 1,400-day peak. The partitions reuse the same stars and observing schedules. The share above zero is a stability check.',480,10.8,14.4)
    section(506,'Choosing the common period on the training stars')
    rows=[]
    for scheme,label in [('original','Original sky halves'),('one_out','Hold out one region at a time')]:
        for centre,text in [('fixed','1,400 days'),('trained','Fit period')]:
            rows.append([label,text]+[fmt(cell(k,scheme,centre)['mean'],3) for k,_,_ in noise])
    table(537,[51,291,421,543],['Prediction scheme','Common peak','Synthetic noise','Visit residuals'],rows,step=22)
    body(656,'Each fitted model can choose from eight periods between 846 and 2,813 days. The single-region rows sum predictions for all 12 regions. Each of those fits uses only the other 11 regions for training.',699,10.65,14.3)
    note(711,65,'Weighting by the local star counts',
         'Matching the census in each region, mass group and distance bin lowers the share of positive splits to 23.6% for synthetic noise and 23.2% for visit residuals.')
    c.showPage()


def page_cui():
    page(27,'Wider orbits','Matching the wider orbits by period',
         'Cui et al. combined radial velocities with astrometry. Four of their 18 wide companions in our mass range have OpenOrbit entries on the same star. None of the four periods agrees to within 20%.',
         [('Cui et al.',CU),('Hipparcos–Gaia',HG),('OpenOrbit',OO),('Gaia NSS',NSS)])
    section(174,'Companions of 5–20 Jupiter masses in Cui et al., Table S1')
    rows=[]
    for au,title in [(2,'2 to 5'),(5,'5 to 20')]:
        for key,label in [('openorbit','OpenOrbit, all'),('unflagged','Zero warnings'),
                         ('gaia','Gaia, astrometry'),('gaia5','Significance at least 5')]:
            r=get('cui_counts',sample=key,mass_low=5,mass_high=20,inside=False,au_low=au)
            rows.append([label,title,r['n'],r['present'],r['within5'],r['within20']])
    table(205,[51,250,306,384,466,543],['Comparison','Range (au)','Cui','With fit','Within 5%','Within 20%'],rows,4,20.)
    body(399,'We matched all 54 hosts by position and Hipparcos identifier. One host has two companions. For this check we accept any Gaia astrometry-only fit and impose no Gaia companion-mass cut. A period match is measured relative to the period reported by Cui et al.',448,10.7,14.)
    body(466,'The wider periods span 12.8 to 71.5 years. Only six of these hosts meet the nearby stellar cuts. None enters our 448-system selection. The two Gaia periods agreeing to 20% on wide systems are below the significance cut. These counts apply to this particular published list.',509,10.7,14.)
    section(541,'How stable is the eccentricity contrast at 10–20 Jupiter masses?')
    rows=[]
    for mode,label in [(False,'Central estimates'),(True,'Intervals inside box')]:
        r=get('cui_eccentricity',mass_low=10,mass_high=20,inside=mode)
        rows.append([label,r['inner']+' / '+r['outer'],fmt(r['inner_mean'],3),fmt(r['outer_mean'],3),
                     fmt(r['contrast'],3),fmt(r['omission_min'],2)+' to '+fmt(r['omission_max'],2)])
    table(572,[51,211,279,342,420,543],['Cut','Counts','Inner','Outer','Difference','Omit one host'],rows,step=21)
    body(646,'Inner and outer give mean eccentricity on either side of 5 au. The second row keeps only orbits with both reported mass and radius intervals wholly within their boxes. The last column shows the range of differences after omitting each host.',685,10.65,14.)
    note(699,78,'The five wide companions have uncertain membership',
         'The mass intervals cross 10 Jupiter masses for HD 142 and HD 156279 and cross 20 for HD 204313. Only HD 72659 and HD 62364 remain under the stricter cut. Such a precision cut can also introduce selection bias.')
    c.showPage()


def page_cls():
    article='https://arxiv.org/abs/2105.11583'
    archive='https://github.com/leerosenthalj/CLSI/tree/689d49178f8cab5a0c8d5291035786423c530953'
    page(28,'Radial velocities','What a longer survey can recover',
         'The California Legacy Survey recovers many simulated wide companions. Its catalogue contains too few high minimum masses to measure a shift of the peak across all three stellar groups.',
         [('Rosenthal et al.',article),('Survey files',archive),('Cui et al.',CU)])
    section(172,'Recovery on 546 stars with log g above 3.9')
    rows=[]
    for group,label in GROUPS+[('all','All')]:
        a,b,r=[get('legacy_recovery',sample='dwarf',group=group,mass_low=5,mass_high=20,region=k)
               for k in ('au2_5','au5_20','outer')]
        rows.append([label,b['stars'],fmt(b['median_years'],1),pct(a['p_selected']),pct(b['p_selected']),
                      pct(b['lower'])+' to '+pct(b['upper']),pct(r['p_selected'])])
    table(202,[51,158,214,281,351,465,543],['Solar masses','Stars','Years','2–5 au','5–20 au','95% for 5–20 au','Outer band'],rows,3,21.5)
    body(323,'These are tests of minimum mass, the companion mass times the sine of inclination. We require a recovered signal, period error within 5% and injected and fitted minimum masses in 5–20 Jupiter masses. Years gives the median observing span. The intervals resample whole stars.',370,10.75,14.35)
    body(390,'The last column uses the band just outside the nominal snow line. The other columns use fixed physical radii. The public archive supplies 1,000 injections for each of 719 stars. Different target lists, mass definitions and trial distributions limit direct comparisons with Gaia.',432,10.75,14.35)
    section(458,'Actual candidates at these minimum masses')
    rows=[]
    for group,label in GROUPS+[('all','All')]:
        v=[get('legacy_counts',sample='dwarf',group=group,mass_low=5,mass_high=20,region=k)
           for k in ('all','au2_5','au5_20')]
        rows.append([label,v[0]['stars'],v[0]['hosts'],*[r['companions'] for r in v]])
    table(489,[51,188,252,357,447,543],['Solar masses','Stars','Hosts','All orbits','2–5 au','5–20 au'],rows,3,20.5)
    body(605,'No candidate passes the projected mass cut on the 142 lowest-mass stars. Of the five wide systems, three have periods matching a Cui companion within 20%. HD 145675 has a different, shorter orbit in the Cui table. Adding the two catalogues would double-count systems.',656,10.75,14.35)
    note(682,95,'Which wide candidates meet the mass cut?',
         'Only HD 68988 c meets both the 10–20 Jupiter minimum mass and 5–20 au cuts. HD 26161 lies just beyond 20 au in this catalogue. Our separate fits with Gaia, Hipparcos and updated velocities put these companions at about 15 and 40 Jupiter masses. See Outer_orbits_EN.pdf for the orbits and assumptions.')
    c.showPage()


def page_takeaway():
    page(29,'Conclusions','What holds across stellar mass?',
         'We can identify a concentration in the detected periods. Its location changes little with stellar mass. The data do not establish a pile-up at a radius proportional to stellar mass.',
         [('OpenOrbit',OO),('NSS selection','https://arxiv.org/pdf/2612.02820'),('Cui et al.',CU),('Gaia archive','https://gea.esac.esa.int/archive/')])
    section(174,'What the current data support')
    points=[
       ('01','A nearly common detected period',
        'The peak is near 1,400 days across 0.6 to 1.4 solar masses. The high-to-low ratio is 1.03 among the original candidates and 0.97 nearby. The nearby Gaia orbital solutions also give 1.04. The estimates share stars and measurements.'),
       ('02','No clear additional alignment with the nominal snow line',
        'Among the 448 nearby detections, 204 lie close to that line. We expect 207 after shuffling periods among similar detections. All three mass groups lie inside the simulated intervals. Some tests favour a rising smooth law and others a fixed peak.'),
       ('03','Weak constraints on a modest moving component',
        'In the highest mass group, only 0.18% of simulated nearby companions in the outer band pass selection with accurate periods under synthetic noise. The observing window can hide a moving feature. We cannot use the observed slope as a formation law.')]
    for j,(id_,title,s) in enumerate(points):
        ypos=201+94*j
        txt(L,ypos+7,id_,20,T,TEAL)
        txt(L+42,ypos,title,11.9,B)
        body(ypos+18,s,ypos+73,10.85,14.4,L+42,R-L-42)
        if j<2:
            line(L,ypos+72,R,ypos+72)
    section(482,'What would change the inference')
    body(504,'The nearby census measures how often OpenOrbit and Gaia both publish a qualifying orbit, or only one does. We simulated selection through OpenOrbit. The complete Gaia NSS search, model ranking and some upstream flags remain unavailable. The original candidate list also lacks a complete record of the stars subject to its external cuts.',555,10.8,14.35)
    body(578,'A stronger test needs a longer time span, independent checks for stellar companions and a survey that recovers an imposed trend reliably. Compare the measured peak with disks of different ages and accretion rates. A present-day stellar mass or luminosity alone cannot specify the disk temperature at formation.',630,10.8,14.35)
    body(650,'The 5–20 au test needs longer coverage. The planning estimate of 35 effective outer companions assumes 75 inner measurements, a difference of 0.15 and scatter of 0.26.',685,10.8,14.35)
    note(700,76,'Reproducing the analysis',
         'See selection/README.md and REPRODUCE.md for data, code and checks. Credit ESA, Gaia, DPAC, OpenOrbit, Gilbert et al., Cui et al., the California Legacy Survey and the Gaia-DR4 project.')
    c.showPage()




def main():
    global c
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=OUT)
    args=p.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    c=Canvas(str(args.out),pagesize=(W,H),invariant=1,pageCompression=1)
    c.setTitle('A test of the Gaia DR4 snow-line concentration across stellar masses')
    c.setAuthor('Gaia DR4 Snowline project')
    c.setSubject('Blind OpenOrbit injection and recovery, host masses and period selection')
    for fn in (page_one,page_two,page_profiles,page_survey,page_matched,page_excess,page_thresholds,page_response,page_predictions,page_power,page_margins,page_fields,page_upper,page_hip,page_velocity,page_gilbert,page_counted,page_time,page_counts,page_joint,page_physical,page_breakdown,page_stress,page_mixture,page_mixture_checks,page_sky,page_cui,page_cls,page_takeaway):
        fn()
    c.save()
    print(args.out)


if __name__=='__main__':
    main()
