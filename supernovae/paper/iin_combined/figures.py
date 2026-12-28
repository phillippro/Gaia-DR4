"""Vector figures for the combined Type IIn Letter, from the local data snapshot."""
import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter, NullLocator
from check import visits, match, read, one, DA, HCC, ROOT
from statistics import median

INK,SLATE,GREY,PALE='#182e42','#4f6578','#b3c1c9','#e0e9ee'
RED,BLUE,VIOLET='#b4471b','#006d79','#524794'
STYLE={DA:(RED,'s','SN 2015da'),HCC:(BLUE,'o','SN 2017hcc')}
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':8.3,
    'axes.spines.top':False,'axes.spines.right':False,'xtick.color':SLATE,'ytick.color':SLATE,
    'text.color':INK,'axes.edgecolor':GREY,'axes.labelcolor':INK,'axes.labelsize':8.6,
    'axes.linewidth':.68,'axes.axisbelow':True,'xtick.labelsize':7.8,'ytick.labelsize':7.8,
    'axes.titleweight':'bold','axes.titlesize':9.0,'legend.frameon':False,'legend.fontsize':7.5,
    'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','xtick.major.size':2.6,
    'ytick.major.size':2.6,'lines.linewidth':1.5,'legend.handlelength':1.6,
    'lines.markersize':4.6,'lines.markeredgewidth':.55,'lines.markeredgecolor':'white',
    'legend.borderaxespad':.2,'axes.titlelocation':'left','axes.titlepad':6})

def save(f,name):
    (ROOT/'figures').mkdir(exist_ok=True)
    f.savefig(ROOT/'figures'/(name+'.pdf'),bbox_inches='tight',pad_inches=.045,
              metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)

def col(rows,k):
    return np.array([float(r[k]) for r in rows])

def panel(a,title):
    a.set_title(title)
    a.grid(axis='y',color=PALE,lw=.58)

def logy(a,limits,ticks):
    a.set(yscale='log',ylim=limits,yticks=ticks)
    a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
    a.yaxis.set_minor_locator(NullLocator())

def optical():
    f,((a,b),(c,d))=plt.subplots(2,2,figsize=(7.25,4.58),gridspec_kw={'width_ratios':[1.14,1]})
    f.subplots_adjust(left=.09,right=.987,bottom=.105,top=.94,hspace=.53,wspace=.32)
    panel(a,'a   Optical fading')
    panel(b,'b   Fraction lost after day 430')
    panel(c,'c   Red photometer, days 740–800')
    panel(d,r'd   H$\alpha$ blend relative to $G$')
    t=np.linspace(245,670,201)
    a.fill_between(t,(t/245)**(-.6),(t/245)**(-1/3),color='#ccd8df')
    a.plot(t,(t/245)**(-1.5),color=SLATE,ls='--',lw=1.15)
    a.text(540,.88,'Steady wind',color=SLATE,ha='center',size=7.6)
    a.text(580,.35,r'$t^{-3/2}$',color=SLATE,ha='center',size=8)
    for x in (245,430,610):a.axvline(x,ls=':',color=GREY,lw=.92)
    b.axvspan(.320,.348,color='#ccd8df')
    b.text(.334,3.44,'Wind',ha='center',color=SLATE,size=7.4)
    c.axhline(0,color=GREY,lw=.95)
    for idx,(name,(color,m,label)) in enumerate(STYLE.items()):
        t,y,e=np.array(visits(name)).T
        norm=np.interp(245,t,y)
        sel=(t>200)&(t<705)
        a.errorbar(t[sel],y[sel]/norm,e[sel]/norm,fmt=m+'-',lw=1.2,color=color,capsize=1.8,
                   label=label,ms=4.2)
        off=.115 if idx==0 else -.115
        for pos,band in enumerate('irgG'):
            r=one('shape',name=name,band=band)
            for l,h,lw,alpha in [('low0.1','high0.1',1.2,.55),('low0','high0',3,1)]:
                b.hlines(pos+off,float(r[l]),float(r[h]),color=color,lw=lw,alpha=alpha)
            b.plot(float(r['ratio']),pos+off,m,color=color,ms=5.3)
        data=[r for r in read('rp_profiles',name=name) if 740<=float(r['t'])<=800]
        x=range(-6,8)
        for key,fmt in [('model','-'),('excess',m)]:
            c.plot(list(x),[median(float(r[key]) for r in data if float(r['sample'])==i)
                            for i in x],fmt,color=color,label=label if key=='excess' else None)
        w=read('rp_windows',name=name,model='reference')
        xx=np.arange(3)+off*.49
        d.plot(xx,col(w,'q'),m+'-',color=color,ms=5.4,lw=1.3)
        d.vlines(xx,col(w,'low'),col(w,'high'),color=color,lw=1.4,zorder=1)
        d.vlines(xx+.044,col(w,'min_drop'),col(w,'max_drop'),color=color,lw=3.2,alpha=.36)
    logy(a,(.018,1.62),[.02,.05,.1,.2,.5,1])
    a.set(xlim=(210,680),xticks=[245,330,430,520,610],xlabel='Rest-frame days since explosion',
          ylabel=r'$G$ flux / day 245 flux')
    a.legend(loc='lower left')
    b.set(ylim=(-.49,3.82),xlim=(0,.55),xticks=np.arange(0,.56,.1),yticks=range(4),
          yticklabels=[r'$i$',r'$r$',r'$g$',r'$G$'],xlabel=r'Late decline fraction $D$')
    c.set(xlim=(-6.5,7.5),ylim=(-6.5,22),xticks=range(-6,7,2),xlabel='RP samples from template peak',
          ylabel='Scaled excess')
    c.legend(loc='upper right',handlelength=1)
    d.set(xticks=range(3),xticklabels=['420–480','550–630','740–800'],xlim=(-.34,2.34),
          ylim=(-1.5,22.5),xlabel='Rest-frame days since explosion',ylabel=r'Feature index $Q$')
    save(f,'optical')

def infrared():
    f,axes=plt.subplots(1,3,figsize=(7.32,2.43))
    f.subplots_adjust(left=.075,right=.983,bottom=.2,top=.88,wspace=.37)
    c=axes[-1]
    panel(c,'c   W1 rise vs. echo limit')
    c.axhspan(.45,1,color='#ebf2f5')
    c.axhline(1,color=SLATE,lw=.8)
    c.axvline(150,color=SLATE,ls=':',lw=.92)
    for idx,(n,(color,m,label)) in enumerate(STYLE.items()):
        a=axes[idx]
        panel(a,('a   ','b   ')[idx]+label)
        q=match(n)
        a.axvspan(q['a'],q['b'],color='#edf1f5')
        t,y,e=np.array(visits(n)).T
        s=(t>=100)&(t<=875)
        a.errorbar(t[s],y[s]/q['G_a'],e[s]/q['G_a'],fmt='o-',color=INK,label=r'$G$',ms=3.6,lw=1.0)
        for band,line,sty in [('W1',RED,'s-'),('W2',VIOLET,'^--')]:
            p=read('clock_chronology',name=n,band=band)
            a.errorbar(col(p,'phase'),col(p,'f'),np.hypot(col(p,'e'),.04605*col(p,'f')),fmt=sty,
                       color=line,ms=4.7,lw=1.2,capsize=1.9,label=band)
        logy(a,(.014,4.2),[.02,.05,.1,.2,.5,1,2,4])
        a.set(xlim=(130,806),xticks=[150,300,450,600,750],xlabel='Rest-frame days')
        if idx==0:a.set_ylabel('Normalized flux')
        a.legend(loc='lower left',handlelength=1.65)
        row=one('clock',name=n,band='W1',source='forced')
        x=np.arange(20,236)
        limit=(q['b']-x)/(q['a']-x)
        c.fill_between(x,float(row['minR'])/limit,float(row['maxR'])/limit,color=color,alpha=.15,lw=0)
        c.plot(x,q['W1_ratio']/limit,color=color,lw=1.5)
        c.plot(150,q['W1_ratio']/q['M150'],m,color=color,ms=5.6)
        c.text(30,1.51 if idx==0 else 1.14,label,color=color,fontsize=7.5)
    c.set(xlim=(20,235),ylim=(.45,1.65),yticks=[.5,.75,1,1.25,1.5],xticks=[50,100,150,200],
          xlabel=r'Onset of local fading $d$ (days)',ylabel=r'W1 flux ratio / $M(d)$')
    c.text(29,.53,'Allowed',color=SLATE,size=7.5)
    save(f,'echo')

def area():
    f,(a,b,c)=plt.subplots(1,3,figsize=(7.32,2.5))
    f.subplots_adjust(left=.07,right=.982,bottom=.196,top=.88,wspace=.43)
    panel(a,'a   SN 2015da, day 518')
    panel(b,'b   Compact source after 810 d')
    panel(c,'c   Extra W2 emission')
    r=[r for r in read('distance',sample='published') if 518<float(r['t'])<519 and float(r['D']) in (34.8,53.2)]
    r.sort(key=lambda row:float(row['D']))
    x=np.arange(2)
    for shift,k,color,label in [(-.17,'W2limit',GREY,'Brightness'),(.17,'W2grey',VIOLET,'Grey with W1')]:
        v=col(r,k)
        a.bar(x+shift,v,width=.32,color=color,label=label,zorder=2)
        for j,y in enumerate(v):
            a.text(j+shift,y+.038,f'{y:.0%}',ha='center',fontsize=7.4,color=INK)
    a.axhline(1,ls='--',lw=.95,color=SLATE)
    a.set(xlim=(-.55,1.55),ylim=(0,1.61),xticks=x,xticklabels=['34.8','53.2'],yticks=[0,.5,1,1.5],
          xlabel='Distance (Mpc)',ylabel='W2 ceiling / measured W2')
    a.legend(loc='upper right',handlelength=1.1)
    for cal,color,ls in [(.05,VIOLET,'-'),(.1,SLATE,'--')]:
        v=sorted(read('radius_ceiling',floor=.05,cal=cal),key=lambda x:float(x['D']))
        b.plot(col(v,'D'),col(v,'chi'),color=color,ls=ls,label=f'{cal:.2f} mag')
        for distance in (34.8,53.2):
            y=float(one('radius_ceiling',floor=.05,cal=cal,D=distance)['chi'])
            b.plot(distance,y,'o',color=color,ms=5.1)
    for x in (34.8,53.2):b.axvline(x,color=GREY,ls=':',lw=.9,zorder=0)
    b.set(xlim=(24,60),ylim=(-1,28),xticks=[25,34.8,45,53.2],xticklabels=['25','34.8','45','53.2'],
          xlabel='Distance (Mpc)',ylabel=r'Fit penalty $\Delta\chi^2$')
    b.legend(loc='upper left',title='Calibration prior',title_fontsize=7.6)
    for law,color,ls,txt in [('uniform',SLATE,'--','Constant fraction'),('ramp',RED,'-','Rising fraction')]:
        z=read('w2_mixture',floor=.05,cal=.05,D=53.2,radius='power',law=law)
        z=sorted(z,key=lambda r:float(r['bound']))
        c.plot(100*col(z,'bound'),col(z,'q'),color=color,ls=ls,label=txt)
        sel=one('w2_mixture',floor=.05,cal=.05,D=53.2,radius='power',law=law,bound=.2)
        c.plot(20,float(sel['q']),'o',ms=5,color=color)
    c.axhline(0,color=SLATE,lw=.85)
    c.axvline(20,color=GREY,ls=':',zorder=0,lw=.9)
    c.set(xlim=(0,35),ylim=(-.37,1.38),xticks=[0,10,20,30],yticks=[-.25,0,.25,.5,.75,1,1.25],
          xlabel='Final extra W2 fraction (%)',ylabel=r'Radius exponent $q$')
    c.legend(loc='upper left')
    save(f,'area')

if __name__=='__main__':
    optical()
    infrared()
    area()
