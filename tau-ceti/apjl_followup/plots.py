"""Rebuild the figures from tabulated reductions alone. No online dependencies."""
from paths import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator,FuncFormatter,MaxNLocator
from functools import lru_cache
import sys
INK='#162E46';GREY='#536879';LIGHT='#CCD7DF';GRID='#E3EAED';PALE='#E8F2F2'
RUST='#B5411A';TEAL='#00716A';BLUE='#2F65A1';GOLD='#AE7111';PURPLE='#754B89'
mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,
    'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':GREY,'axes.labelsize':8.4,
    'font.size':8.2,'axes.titleweight':'bold','xtick.labelsize':7.6,'ytick.labelsize':7.6,
    'axes.titlesize':9.1,'xtick.color':GREY,'ytick.color':GREY,
    'xtick.major.size':3.,'ytick.major.size':3.,'xtick.major.width':.65,'ytick.major.width':.65,
    'xtick.major.pad':3,'ytick.major.pad':3,'axes.linewidth':.72,'lines.linewidth':1.35,
    'legend.fontsize':7.6,'legend.frameon':False,'legend.handlelength':1.6,
    'legend.borderaxespad':.15,'legend.handletextpad':.5,'legend.columnspacing':1.,
    'mathtext.fontset':'dejavusans','axes.spines.top':False,'axes.spines.right':False,
    'axes.unicode_minus':True,'axes.axisbelow':True,'grid.color':GRID,'grid.linewidth':.58,
    'savefig.transparent':False,'savefig.facecolor':'white','hatch.linewidth':.6})
MPS='m s⁻¹'
TAG={'Tau Ceti':'τ Ceti','Delta Pav':'δ Pav','Beta Hyi':'β Hyi','Tabit':'π³ Ori','Rana':'δ Eri','Alpha Cir':'α Cir'}
def display(s):
    return TAG.get(s,s) if not s.endswith(' OA') else TAG.get(s[:-3],s[:-3])+' (OA)'
@lru_cache(None)
def tab(k):return out(k)
def heading(ax,t,idx='',y=1.06):
    if idx:
        ax.text(0.,y,idx,ha='left',va='bottom',transform=ax.transAxes,fontsize=9.4,color=TEAL,fontweight='bold')
    ax.text(.0 if not idx else .066 if ax.get_position().width<.53 else .034,y,t,transform=ax.transAxes,
            va='bottom',ha='left',fontsize=8.95,color=INK,fontweight='bold')
def decorate(ax,x=False):
    ax.grid(axis='both' if x else 'y')
    for edge in ['bottom','left']:ax.spines[edge].set_color('#8496A3')
def export(fig,name,desc):
    fig.savefig(FIG/(name+'.pdf'),metadata={'Title':desc,'Author':'','CreationDate':None,'ModDate':None,'Creator':'Matplotlib'})
    if '--preview' in sys.argv:fig.savefig(TMP/(name+'.png'),dpi=150)
    plt.close(fig)
def marker(m='o',fc=TEAL,edge=None,text='',size=5):
    return Line2D([],[],marker=m,color='none',mfc=fc,mec=edge or fc,markeredgewidth=.85,ms=size,label=text,linestyle='')
def line(col,txt,ls='-',lw=1.4):
    return Line2D([],[],color=col,lw=lw,ls=ls,label=txt)
def emdash(x,pos=None):return ('%g'%x).replace('-','−')

def geometry():
    fig=plt.figure(figsize=(7.14,4.70))
    a=fig.add_axes([.076,.574,.35,.335])
    b=fig.add_axes([.537,.574,.436,.335])
    c=fig.add_axes([.092,.116,.88,.316])
    sid=PILOTS['Tau Ceti'][-1]
    d=tab('aspect_visits')
    d=d[d.source_id==sid]
    lat=tab('aspect').set_index('source_id').loc[sid,'ecl']
    def ellipse(x):
        return np.sin(x),-np.sin(np.deg2rad(lat))*np.cos(x)
    u,v=ellipse(np.linspace(0,2*np.pi,301))
    a.axvline(0.,color=LIGHT,lw=.7)
    a.axhline(0.,color=LIGHT,lw=.7)
    a.plot(u,v,color=BLUE)
    a.plot(-v,u,color=RUST,lw=1.45)
    x,y=ellipse(np.deg2rad(56))
    for p,q,color in [(x,y,BLUE),(-y,x,RUST)]:
        a.annotate('',xy=(p,q),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',lw=1.1,color=color,shrinkA=0.,shrinkB=0.,mutation_scale=8.5))
    a.plot(*np.array([[x,y],[x-y,y+x],[-y,x]]).T*.14,color=GREY,lw=.65)
    a.text(.52,.59,'Parallax',color=BLUE,fontsize=7.8)
    a.text(-1.72,-.93,'Rotated\nby 90°',color=RUST,fontsize=7.8)
    a.set_aspect('equal',adjustable='datalim')
    a.set_ylim(-1.2,1.2);a.set_xlim(-1.92,1.92)
    a.set_xticks([-1,0,1]);a.set_yticks([-1,0,1]);a.set_xlabel('Ecliptic east');a.set_ylabel('Ecliptic north')
    heading(a,'Sky plane of τ Ceti','a')
    t=(d.date-EPOCH)/Y+2017.5
    decorate(b)
    b.axhline(0,color=LIGHT,lw=.7)
    b.axhline(-1/np.sqrt(2),ls='--',color=RUST,lw=.7,alpha=.55)
    b.scatter(t,d.fw,s=13,c=BLUE,alpha=.85,lw=.3,ec='white')
    b.scatter(t,-d.fz,s=12,c=RUST,marker='s',alpha=.82,lw=.3,ec='white')
    b.set_ylim(-.98,.96);b.set_xlim(2014.78,2020.32)
    b.set_yticks([-.7,0,.7]);b.set_xticks(np.arange(2015,2021))
    b.ticklabel_format(axis='x',useOffset=False,style='plain')
    b.set_xlabel('Observation year');b.set_ylabel('Along-scan projection')
    heading(b,'What Gaia measures','b')
    b.text(.985,.505,'Parallax',color=BLUE,ha='right',va='bottom',transform=b.transAxes,fontsize=7.3,
           bbox=dict(fc='white',ec='none',alpha=.9,pad=.2))
    b.text(.98,.023,'Rotated by 90°',color=RUST,ha='right',va='bottom',transform=b.transAxes,fontsize=7.45)
    scanned=tab('constant_scans').set_index('source_id')
    periods=tab('constant_periods')
    P=periods.period.values
    mat=scanned[periods.key].values
    lo,med,hi=np.quantile(mat,[.10,.50,.90],axis=0)
    ref=scanned.loc[sid,periods.key].values
    c.axvspan(310,410,color=PALE,lw=0,zorder=-4)
    c.axvline(Y,color=GREY,ls=':',lw=.85,zorder=1)
    c.fill_between(P,lo,hi,color='#B9CDD6',lw=0,alpha=.86)
    c.plot(P,med,color=INK,lw=1.6)
    c.plot(P,ref,color=RUST,lw=1.2)
    p=385.2
    y0=ref[np.argmin(abs(P-p))]
    c.scatter([p],[y0],s=19,c=RUST,ec='white',lw=.55,zorder=5)
    c.annotate('τ Ceti at 385.2 d\n%.1f%% of offset power'%(100*y0),xy=(p,y0),xytext=(431,.85),
               arrowprops=dict(arrowstyle='-',shrinkA=4,shrinkB=3,color=RUST,lw=.8),
               fontsize=7.75,color=RUST,ha='left',va='center')
    c.set_xlim(210,510);c.set_ylim(0,1.075)
    c.set_xticks([210,260,310,365.25,410,460,510])
    c.set_xticklabels(['210','260','310','365.25','410','460','510'])
    c.set_xlabel('Trial circular period (days)')
    c.set_ylabel('Fraction of power fit')
    c.set_yticks([0,.25,.5,.75,1.]);c.yaxis.set_major_formatter(FuncFormatter(emdash))
    decorate(c)
    heading(c,'Circular-orbit response to a constant along-scan offset','c')
    c.legend(handles=[line(INK,'Median of 226 stars'),Patch(fc='#B9CDD6',label='10th–90th percentiles'),
                      line(RUST,'τ Ceti')],loc='upper left',borderaxespad=.5)
    export(fig,'geometry','Near-year response of Gaia DR4 scan patterns to a constant along-scan error')


def calibration():
    fig=plt.figure(figsize=(7.14,4.22))
    a=fig.add_axes([.110,.143,.395,.758])
    h=tab('orientation')
    w=tab('orientation_scores')
    t=h[h.middle&h.eligible].merge(w[w.method=='median'].pivot(index='source_id',columns='model',values='gain_fixed'),on='source_id')
    assert len(t)==17 and t.run.eq('supp').all()
    t=t.sort_values('raw').reset_index(drop=True)
    y=np.arange(len(t))
    a.axvspan(-306,0,color='#FAEFEB',lw=0,zorder=-1)
    a.axvline(0,color=INK,lw=.75)
    a.hlines(y,t.visits,t.raw,color='#9AAAB5',lw=.8,zorder=2)
    for v,c,m in [('raw',BLUE,'o'),('visits',RUST,'D')]:
        a.scatter(t[v],y,facecolors=np.where(t.external,c,'white'),edgecolors=c,lw=.95,s=16 if m=='D' else 21,marker=m,zorder=3)
    a.set_yticks(y);a.set_yticklabels([str(int(n)) for n in t.HIP])
    for tick,e in zip(a.get_yticklabels(),t.external):
        if e:tick.set_fontweight('bold')
    a.tick_params(axis='y',pad=4,length=0,labelsize=7.2)
    a.set_ylim(-.8,17.7);a.set_xlim(-298,398)
    a.set_xticks([-200,0,200,400]);a.grid(axis='x')
    a.set_xlabel('Held-out RMS gain (µas)')
    a.text(-.035,.989,'HIP',ha='right',va='top',transform=a.transAxes,color=GREY,fontsize=7.25)
    a.text(-137,17.15,'Visit model',ha='center',va='center',color=RUST,fontsize=7.9)
    a.text(205,17.15,'Uncorrected',ha='center',va='center',color=BLUE,fontsize=7.9)
    heading(a,'Fixed catalogue orbit','a',1.042)
    p=tab('matched_intervals')
    z=p[(p.method=='median')&(p.background=='constant')&(p.event=='recovered')]
    for i,alpha in enumerate([300,600]):
        b=fig.add_axes([.626,.570-.427*i,.352,.331])
        h=z[z.alpha==alpha].sort_values('period')
        for j,(model,color,mark) in enumerate([('raw',BLUE,'o'),('old',TEAL,'^'),('visits',RUST,'D')]):
            d=h[h.model==model]
            assert len(d)==4
            b.errorbar(np.arange(4)+(j-1)*.205,d['mean']*100,
                    yerr=np.array([d['mean']-d.lo,d.hi-d['mean']])*100,
                    ls='',ecolor=color,elinewidth=.94,capsize=1.85,capthick=.82,
                    marker=mark,mfc=color,mec='white',mew=.42,ms=5.35)
        b.set_ylim(12+40*i,54+40*i)
        b.set_yticks(np.arange(20,55,10)+40*i);b.set_xlim(-.54,3.54)
        b.set_ylabel('Recovered (%)')
        b.set_xticks(range(4));b.set_xticklabels(['160','365.25','385.2','642'] if i==1 else ['']*4)
        if i:b.set_xlabel('Injected period (days)')
        decorate(b)
        heading(b,'Injections at %d µas'%alpha,'bc'[i],1.09)
        if not i:
            b.legend(handles=[marker('o',BLUE,text='Raw'),marker('^',TEAL,text='Affine'),marker('D',RUST,text='Visit')],ncol=3,
                     handlelength=.9,loc='upper left',fontsize=7.15,borderaxespad=.08,handletextpad=.32)
    export(fig,'calibration','Predictive performance on fixed orbits and injected signals')


def case_data(name,model=None,variant='base'):
    what=tab('joint_fixed')
    data=tab('joint_points')
    r=next(z for z in tab('orbits').itertuples() if z.label==name)
    def choose(t):return t[(t.label==name)&(t.method=='median')&(t.variant==variant)]
    q=choose(what)
    model=model or ('visits' if 'visits' in set(q.model) else 'raw')
    j,=q[q.model==model].itertuples()
    pts=choose(data)
    pts=pts[pts.model==model]
    assert len(pts)>0 and set(pts.block)==set(j.blocks)
    return r,j,pts

def rv_phase(r,j,z):
    from physical import dynamical,ephemeris,nominal
    ph=np.linspace(0,1,721)
    t=(z.t.values-EPOCH-r.t0)/r.P%1
    def v(x,q):
        return dynamical(x*r.P+r.t0,ephemeris(r),r.plx,True)@q
    ref=nominal(r,-1 if j.node_sign=='minus' else 1)[-2:]
    com=np.array([j.q4,j.q5])
    y=z.value.values-z.common.values+v(t,com)
    assert np.isclose(np.hypot(*com)*KFAC/(1e3*r.plx*r.P*np.sqrt(1-r.e**2)),j.K)
    return ph,v(ph,ref),v(ph,com),t,y

def pairfits():
    fig=plt.figure(figsize=(7.14,6.46))
    desc=['Published orbit','Common orbit']
    fig.legend(handles=[marker('o',BLUE,text='Data'),line(RUST,desc[0],'--'),line(TEAL,desc[1]),
             marker('D',TEAL,text='Common orbit at each scan',size=4)],loc='upper center',ncol=4,
             bbox_to_anchor=(.525,.998),fontsize=7.8)
    for col,name in enumerate(['Tau Ceti','HD 33564']):
        r,j,d=case_data(name)
        for i,key in enumerate(['V','G','H']):
            a=fig.add_axes([.099+.482*col,.709-.320*i,.391,.195])
            z=d[d.block==key];n=len(z)
            a.axhline(0,color=LIGHT,lw=.8)
            if key=='V':
                ph,ref,com,t,y=rv_phase(r,j,z)
                a.plot(ph,ref,c=RUST,ls='--',lw=1.23,zorder=4)
                a.plot(ph,com,c=TEAL,lw=1.6,zorder=5)
                a.errorbar(t,y,z.error.values,ls='',color=BLUE,marker='o',ms=4 if col else 1.7,
                            mew=0.,elinewidth=.64,ecolor='#7F99AE',alpha=1 if col else .29)
                lim=[58,333][col];a.set_xlim(-.021,1.021);a.set_ylim(-lim,lim)
                assert max(abs(y))<lim
                a.set_xticks([0,.25,.50,.75,1.])
                a.xaxis.set_major_formatter(FuncFormatter(emdash))
                a.set_ylabel('Velocity ('+MPS+')');a.set_xlabel('Phase at %.1f days'%r.P,labelpad=1)
                title=display(name)+'   ·   '+['HARPS + Lick','ELODIE'][col]
            else:
                x=z.template/1000.;y=z.value/1000.
                a.axvline(0,color=LIGHT,lw=.7)
                xl=[(-.635,.42),(-.49,.32),(-.26,.93),(-.395,.205)][(i-1)*2+col]
                yl=[(-1.12,.89),(-.745,.745),(-2.65,3.14),(-5.15,5.15)][(i-1)*2+col]
                assert y.min()>yl[0] and y.max()<yl[1] and x.min()>xl[0] and x.max()<xl[1]
                a.set_xlim(xl);a.set_ylim(yl)
                a.plot(xl,xl,color=RUST,ls='--',lw=1.15,zorder=4)
                a.errorbar(x,y,z.error/1000.,ls='',marker='o',mfc=BLUE,mew=0,ms=3.,ecolor='#BDCDD9',
                           elinewidth=.55,alpha=.84)
                a.scatter(x,z.common/1000.,c=TEAL,s=8.8,alpha=.90,edgecolors='white',lw=.23,marker='D',zorder=5)
                a.set_ylabel('Along scan (mas)')
                a.set_xlabel('Published model (mas)',labelpad=1.8)
                a.xaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,1.5,2,2.5,3,4,5,10]))
                a.yaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,1.5,2,2.5,3,4,5,10]))
                title=(['Gaia with visit correction','Gaia uncorrected'][col] if i==1 else 'Hipparcos')+'   ·   '+str(n)+' scans'
            decorate(a)
            heading(a,title,'abcdef'[2*i+col],1.066)
    export(fig,'joint','Conditional common fits to velocities, Gaia DR4 and Hipparcos for τ Ceti and HD 33564')


def census(preview=False):
    d=tab('field_coverage').merge(tab('field_measurements').query("method=='median'"),on='source_id',validate='one_to_one')
    pairs=read(R/'magnitude_extension/data/pairs.tsv').query("method=='median'").dropna(subset=['all_pairs'])
    assert len(d)==471 and len(pairs)==443 and set(pairs.source_id)<=set(d.source_id)
    from scipy.stats import binom
    fig=plt.figure(figsize=(7.14,5.53))
    a=fig.add_axes([.087,.596,.324,.308])
    b=fig.add_axes([.52,.596,.456,.308])
    c=fig.add_axes([.098,.107,.375,.315])
    e=fig.add_axes([.599,.107,.377,.315])
    h=tab('orientation').query("run=='supp'").copy()
    for j,(t,col,name) in enumerate([(h[h.G<4],RUST,'G < 4'),(h[h.G>=4],BLUE,'4 ≤ G < 6')]):
        counts=np.histogram(t.period,bins=[210,310,410,510])[0]
        assert counts.sum()==len(t)
        xx=np.arange(3)+.18*(2*j-1)
        a.bar(xx,counts/len(t)*100,width=.327,color=col,alpha=.92,zorder=3,label=name)
        for x,n in zip(xx,counts):a.text(x,n/len(t)*100+1.8,str(n),ha='center',va='bottom',fontsize=7.45,color=col)
    a.set_ylim(0.,100.9);a.set_xlim(-.56,2.56)
    a.set_xticks(range(3));a.set_xticklabels(['210–310','310–410','410–510'],fontsize=7.05)
    a.set_xlabel('Period (days)');a.set_ylabel('Share of G bin (%)')
    a.legend(loc='upper right',fontsize=6.92,handlelength=.87,borderaxespad=0,handletextpad=.35,
             bbox_to_anchor=(1.025,.975),labelspacing=.25)
    a.set_yticks([0,20,40,60,80,100])
    decorate(a);heading(a,'Period distribution','a',1.16)
    b.axvspan(2.16,3.81,color=PALE,zorder=-4,lw=0)
    b.axvline(3.81,color=GREY,ls=':',lw=.9)
    b.axhline(0.,color='#92A7B5',lw=.8)
    for sub in [False,True]:
        k=h[h.middle==sub]
        b.scatter(k.G,k.cos_minus,s=21.6 if sub else 14.,c=RUST if sub else 'white',ec='white' if sub else GREY,
                  lw=.42 if sub else .7,marker='o' if sub else 's',zorder=3 if sub else 2,alpha=.87)
    b.set_xlim(2.19,6.07);b.set_ylim(-1.10,1.119)
    b.set_ylabel('Signed alignment, C')
    b.set_yticks([-1,-.5,0,.5,1]);b.yaxis.set_major_formatter(FuncFormatter(emdash))
    b.set_xlabel('Gaia G magnitude')
    b.set_xticks([2.5,3.,3.5,4.,4.5,5.,5.5,6.])
    b.text(2.32,-.945,'G < 3.81',fontsize=7.25,color=TEAL)
    b.legend(handles=[marker('o',RUST,text='310–410 days',size=4.5),marker('s','none',GREY,'Shoulders',size=4)],
             loc='lower left',ncol=2,bbox_to_anchor=(-.025,1.005),fontsize=7.1,handletextpad=.24)
    decorate(b);heading(b,'Orientation of published orbits','b',1.16)
    def sy(x):return np.arcsinh(x/.12)
    for ax,frame,key,color,ylabel,title,letter in [
        (c,d,'offset',BLUE,'AL intercept (mas)','Offset along the scan','c'),
        (e,pairs,'all_pairs',TEAL,'Field 2 − field 1 (mas)','Paired field differences','d')]:
        y=frame[key]/1000.
        ax.axvspan(2.81,3.81,color=PALE,zorder=-6,lw=0)
        ax.axhline(0.,color=INK,lw=.8,zorder=0)
        ax.scatter(frame.G,sy(y),s=8.1,c=color,ec='white',lw=.22,alpha=.59,zorder=2)
        for k in [2.81,3.81,4.,4.5,5.,5.5]:
            ax.axvline(k,color=GREY if k==3.81 else LIGHT,zorder=-3,lw=.65,ls=':' if k==3.81 else '-')
        for k,g in frame.groupby('band'):
            t=np.sort(g[key].values)/1000.
            i=max(0,int(binom.ppf(.025,len(t),.5))-1)
            x=g.G.median()
            ax.plot([x,x],sy(np.array([t[i],t[-1-i]])),color=RUST,lw=2.3,solid_capstyle='round',zorder=4)
            ax.plot(x,sy(np.median(t)),marker='D',mec='white',mew=.44,mfc=RUST,ms=4.9,zorder=5)
        ax.set_xlim(1.,6.12)
        assert frame.G.min()>1 and frame.G.max()<6 and abs(y).max()<17.5
        ax.set_xticks([1,2,3,4,5,6])
        ax.set_ylabel(ylabel);ax.set_xlabel('Gaia G magnitude')
        tt=np.array([-10,-1,-.2,0.,.2,1,10.])
        ax.set_ylim(sy(-18.),sy(18.))
        ax.set_yticks(sy(tt));ax.set_yticklabels([emdash(v) for v in tt])
        ax.legend(handles=[marker('o',color,text=f'{len(frame)} stars',size=3.7),marker('D',RUST,text='Binned medians',size=4.1)],
                  loc='lower left',ncol=2,bbox_to_anchor=(-.024,1.005),handlelength=1.1,
                  handletextpad=.26,columnspacing=.98,fontsize=7.1)
        decorate(ax);heading(ax,title,letter,1.16)
    if preview:fig.savefig(TMP/'census.png',dpi=150);plt.close(fig)
    else:export(fig,'census','Supplementary Gaia DR4 catalogue and independent field comparison')

if __name__=='__main__':
    geometry()
    calibration()
    pairfits()
    census()

