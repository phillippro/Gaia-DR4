"""Vector figures and reproducible, machine-readable tables for the ApJ manuscript."""
import json,csv,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.ticker import MaxNLocator,AutoMinorLocator,MultipleLocator
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
from predictions import *
from setup_fit import get, RHO, PA, SIG_R,SIG_T,IMAGE_JD
SCI=WORK/'sphere/science'
FIG=PAPER/'figures'
NAVY='#152E47';BLUE='#285B8C';TEAL='#008B82';COPPER='#B44728';GOLD='#EDA94B'
GREY='#5A6775';PALE='#EDF2F4';PURPLE='#795693'
COLORS=[BLUE,COPPER,TEAL,PURPLE,'#826737','#2496BB','#D77527']
plt.rcParams.update({'font.size':8.3,'axes.titlesize':9.2,'axes.labelsize':8.5,'axes.titleweight':'medium',
        'axes.labelcolor':NAVY,'axes.edgecolor':NAVY,'axes.linewidth':.75,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
        'axes.titlecolor':NAVY,'xtick.color':NAVY,'ytick.color':NAVY,'xtick.direction':'in','ytick.direction':'in',
        'xtick.top':True,'ytick.right':True,'font.family':'DejaVu Sans','text.color':NAVY,'legend.fontsize':7.1,
        'legend.frameon':False,'savefig.facecolor':'white','pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'dejavusans'})
def save(fig,name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight',pad_inches=.05,dpi=320)
    fig.savefig(PAPER/'review'/(name+'.png'),bbox_inches='tight',pad_inches=.05,dpi=156)
    plt.close(fig)
def band(ax,x,ys,c=TEAL,label=None):
    y=np.quantile(ys,LEVELS,axis=0)
    ax.fill_between(x,y[0],y[4],color=c,alpha=.12,lw=0)
    ax.fill_between(x,y[1],y[3],color=c,alpha=.22,lw=0)
    ax.plot(x,y[2],color=c,lw=1.15,label=label)
def ellipse(ax,xy,cov,level=1.,color=TEAL):
    w,v=np.linalg.eigh(cov)
    theta=np.rad2deg(np.arctan2(v[1,1],v[0,1]))
    ax.add_patch(Ellipse(xy,2*level*np.sqrt(w[-1]),2*level*np.sqrt(w[0]),angle=theta,
                         fill=False,lw=1.05,color=color,zorder=5))
def frame(ax,title=None):
    ax.grid(axis='y',lw=.42,alpha=.62,color='#B7C5CF')
    ax.set_axisbelow(True)
    if title:ax.set_title(title,loc='left',fontsize=9.2,pad=5)
def image():
    fig=plt.figure(figsize=(7.02,4.34))
    gs=fig.add_gridspec(2,4,height_ratios=[1.,1.2],wspace=.13,hspace=.31)
    for i,label in enumerate(H2):
        ax=fig.add_subplot(gs[0,i])
        r=get(label)
        with np.load(SCI/(label+'_stamp.npz')) as f:
            a=f['response'];u=f['east'];v=f['north']
        axes=(u.max(),u.min(),v.min(),v.max())
        ax.imshow(a[:,::-1],extent=axes,cmap='magma',vmin=-.35,vmax=1.07,origin='lower',interpolation='bilinear')
        if i==0:
            ax.plot(RHO[1]*np.sin(PA[1]),RHO[1]*np.cos(PA[1]),marker='+',ms=10,mew=1.35,color='#53F2E3')
            ax.text(u.min()+38,v.min()+11,'E',ha='right',va='center',fontsize=7,color='white')
            ax.text(u.min()+12,v.min()+32,'N',ha='center',fontsize=7,color='white')
            ax.annotate('',(u.min()+34,v.min()+11),(u.min()+12,v.min()+11),arrowprops=dict(arrowstyle='->',lw=.75,color='white',shrinkA=0,shrinkB=0))
            ax.annotate('',(u.min()+12,v.min()+29),(u.min()+12,v.min()+10),arrowprops=dict(arrowstyle='->',lw=.75,color='white',shrinkA=0,shrinkB=0))
        x,y=r['en_mas']
        ax.add_patch(plt.Circle((x,y),15,fill=False,lw=.75,color='white'))
        ax.plot([u.max()-9,u.max()-49],[v.min()+12]*2,color='white',lw=1.35,solid_capstyle='butt')
        ax.text(u.max()-29,v.min()+16,'40 mas',color='white',fontsize=6.8,ha='center')
        ax.set(xticks=[],yticks=[])
        ax.set_title(label[:10],fontsize=8.3,pad=3)
        ax.text(.045,.92,'H2',transform=ax.transAxes,va='center',fontsize=7.5,color='white',weight='bold')
        ax.text(.95,.92,'$t=%.1f$'%r['score'],transform=ax.transAxes,ha='right',va='center',fontsize=7.5,color='white')
    # All responses compared with the same signed true north reference.
    ax=fig.add_subplot(gs[1,:2]);bx=fig.add_subplot(gs[1,2:])
    frame(ax);frame(bx)
    ax.set_position([.125,.11,.338,.36]);bx.set_position([.56,.11,.34,.36])
    data=list(csv.DictReader((WORK/'sphere/fields/checks.csv').open()))
    for ch,k in enumerate(['H2','H3']):
        z=[r for r in data if int(r['release'])==4 and int(r['n'])>=6 and int(r['channel'])==ch]
        time=Time([r['dp_id'][6:] for r in z],format='isot').jyear
        angle=[float(r['residual']) for r in z];sig=[float(r['jack_angle']) for r in z]
        ax.errorbar(time+.023*ch,angle,yerr=sig,fmt=['o','s'][ch],ms=3.5,c=[BLUE,TEAL][ch],
                    markerfacecolor=[BLUE,'white'][ch],mew=.95,lw=.76,label=k,capsize=1.6)
    ax.set(ylim=(-.169,.17),xlim=(2015.5,2020.12),xticks=[2016,2017,2018,2019,2020],
           xlabel='47 Tuc observation year',ylabel='North residual (deg)')
    ax.legend(loc='lower left',ncol=2,handletextpad=.4,borderpad=.2)
    ax.yaxis.set_major_locator(MultipleLocator(.1));ax.axhline(0,lw=.65,c=GREY)
    ax.annotate('Pupil tracking',xy=(2015.91,.0718),xytext=(2016.4,.124),fontsize=6.6,arrowprops={'arrowstyle':'-','lw':.58,'color':GREY})
    for id0,lbl,color in zip(H2,['2016','2018 Jul 30','2018 Jul 31','2019'],[BLUE,TEAL,COPPER,PURPLE]):
        a=get(id0)
        e=np.array(a['shift_en_mas'])
        bx.plot(e[:,0],e[:,1],'.',color=color,ms=2.8,alpha=.6,label=lbl)
    bx.axvline(0,c=GREY,lw=.54);bx.axhline(0,c=GREY,lw=.54)
    bx.set(xlim=(-5.1,5.1),ylim=(-4.8,4.8),xlabel='Recovered minus injected east (mas)',ylabel='North difference (mas)')
    bx.legend(ncol=2,loc='upper center',fontsize=6.2,markerscale=1.4,borderpad=0.,columnspacing=.6,handletextpad=.1)
    save(fig,'imaging')

def astrometry_table():
    ids=[K15,H2[0],K1,J3,*H2[1:]]
    rows=[]
    for key in ids:
        a=get(key);n=a['night']
        j=json.loads((WORK/'sphere/outputs'/(key+'.json')).read_text())
        _,days,xy,cov=relative(sphere=[key],gravity=[])
        p=xy[0];M=np.array([p,[p[1],-p[0]]])/rho(p)
        sr,st=np.sqrt(np.diag(M@cov@M.T))
        se,sn=np.sqrt(np.diag(cov))
        e=np.array(a['shift_en_mas'])
        rows.append(dict(utc=n,band=a['band'],use='orbit' if key in H2 else ('tentative' if key==K15 else 'validation'),
                    mjd_utc=round(a['mjd'],8),ndit=j['n'],accepted=a['n'],usable=a['n_unmasked'],field_rotation_deg=round(j['rotation_deg'],3),
                    score=round(a['score'],2),rho_mas=round(rho(p),3),e_rho_mas=round(sr,3),pa_deg=round(pa(p),4),
                    e_pa_deg=round(np.rad2deg(st/rho(p)),4),east_mas=round(p[0],4),north_mas=round(p[1],4),
                    e_east_mas=round(se,4),e_north_mas=round(sn,4),correlation=round(cov[0,1]/se/sn,5),injections=len(e),
                    scatter_east_mas=round(e[:,0].std(ddof=1),3),scatter_north_mas=round(e[:,1].std(ddof=1),3)))
    table(PAPER/'sphere_astrometry.csv',rows)
    labels,t,p,C=relative()
    labels=[a+' '+v for a in labels for v in ['E','N']]
    table(PAPER/'image_covariance_mas2.csv',[dict(axis=k,**dict(zip(labels,line))) for k,line in zip(labels,C)])
    print([(r['band'],r['rho_mas'],r['e_rho_mas'],r['pa_deg'],r['e_pa_deg']) for r in rows],flush=True)
if __name__=='__main__':
    image();astrometry_table()
