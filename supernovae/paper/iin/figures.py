from common import *
from photometry import visits,T
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.lines import Line2D
import rvs

colors=['#006C84','#B14922']
marks=['o','s']
labels=['SN 2017hcc','SN 2015da']
grey='#55636F'
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix',
    'font.size':10,'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,
    'legend.fontsize':9,'legend.frameon':False,'axes.spines.top':False,
    'axes.spines.right':False,'axes.edgecolor':'#324350','axes.linewidth':.7,
    'xtick.direction':'out','ytick.direction':'out','pdf.fonttype':42,
    'axes.titlelocation':'left','axes.titlesize':10.5,'lines.linewidth':1.3})
def save(fig,name):
    fig.savefig('figures/'+name+'.pdf',bbox_inches='tight',pad_inches=.04,
                metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def key(ax,**kw):
    ax.legend([Line2D([],[],marker=m,color=c,lw=1,ms=5) for m,c in zip(marks,colors)],
              labels,handlelength=1.5,**kw)
def shapes():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.92),gridspec_kw={'width_ratios':[1.35,1]})
    fig.subplots_adjust(wspace=.33)
    df=pd.read_csv('results/shape.csv')
    t=np.linspace(245,670,250)
    a.fill_between(t,(t/245)**(-.6),(t/245)**(-1/3),color='#CFD8DF')
    a.plot(t,(t/245)**(-1.5),color=grey,ls='--',lw=1)
    a.text(536,.848,'Steady wind',color=grey,ha='center',size=9)
    a.text(565,.34,r'$t^{-3/2}$',color=grey,ha='center',size=10)
    for x in T:a.axvline(x,ls=':',lw=.8,color='#8E99A6',ymax=.905)
    b.axvspan(.320,.348,color='#DCE3E8')
    b.axvline(.159,ymax=.865,color=grey,ls='--',lw=1)
    b.text(.159,3.52,r'$^{56}$Co',ha='center',color=grey,fontsize=9)
    b.text(.334,3.52,'Wind',ha='center',color=grey,fontsize=9)
    for j,n in enumerate(SNe):
        col=colors[j];mark=marks[j]
        v=df[df.name==n].reset_index(drop=True)
        d=visits(n)
        d=d[d.t.between(200,710)]
        f=v.F1[0]
        a.errorbar(d.t.values,d.f.values/f,d.e.values/f,fmt=mark+'-',ms=4.3,mew=.45,
                   mec='white',color=col,capsize=1.7,lw=1.3)
        off=.12 if j else -.12
        for i,row in v.iterrows():
            y=3-i+off
            b.plot([row['low0.1'],row['high0.1']],[y,y],color=col,alpha=.42,lw=1.2)
            b.plot([row.low0,row.high0],[y,y],color=col,lw=2.6)
            b.plot(row.ratio,y,mark,ms=5.7,color=col,mec='white',mew=.5)
    a.set(yscale='log',xlim=(200,680),ylim=(.018,1.55),xlabel='Rest-frame days since explosion',
          ylabel=r'$G$ flux relative to day 245',xticks=[245,330,430,520,610])
    a.set_yticks([.02,.05,.1,.2,.5,1.])
    a.yaxis.set_major_formatter(mt.FuncFormatter(lambda x,_:f'{x:g}'))
    a.yaxis.set_minor_locator(mt.NullLocator())
    key(a,loc='lower left',borderaxespad=.35)
    b.set(xlim=(0,.56),ylim=(-.54,3.89),yticks=[0,1,2,3],
          yticklabels=[r'$i$',r'$r$',r'$g$',r'$G$'],xlabel=r'Late decline fraction $D$')
    for y in [.5,1.5,2.5]:b.axhline(y,color='#D6DDE2',lw=.55,zorder=-1)
    a.set_title('(a)  Observed fading')
    b.set_title('(b)  Timing of the decline')
    save(fig,'declines')
def rpfigure():
    p=pd.read_csv('results/rp_profiles.csv')
    q=pd.read_csv('results/rp_windows.csv')
    q=q[q.model=='reference']
    fig=plt.figure(figsize=(7.1,2.95))
    grid=fig.add_gridspec(2,2,width_ratios=[1.,1.32],hspace=.36,wspace=.39)
    a=fig.add_subplot(grid[0,0]);b=fig.add_subplot(grid[1,0]);c=fig.add_subplot(grid[:,1])
    for ax,lo,hi,lab in [(a,420,480,'(a)  Days 420–480'),(b,740,800,'(b)  Days 740–800')]:
        ax.axhline(0,lw=.7,c='#ADBAC2')
        for j,n in enumerate(SNe):
            v=p[(p.name==n)&p.t.between(lo,hi)]
            v=v.groupby('sample')[['excess','model']].median().reset_index()
            v=v[v['sample'].between(-6,7)]
            ax.plot(v['sample'].values,v.model.values,color=colors[j],lw=1.35)
            ax.plot(v['sample'].values,v.excess.values,marks[j],color=colors[j],mec='white',mew=.4,ms=4.3)
        ax.set(xlim=(-6.5,7.5),ylim=(-7.,23.),yticks=[0,10,20],xticks=[-6,-4,-2,0,2,4,6])
        ax.set_title(lab,pad=3)
    a.tick_params(labelbottom=False)
    b.set_xlabel('RP sample offset from line peak')
    fig.text(.046,.49,'Scaled residual',ha='center',va='center',rotation=90,size=11)
    for x in [1.5,2.5]: c.axvline(x,ls=':',color='#D0D8DC')
    for j,n in enumerate(SNe):
        v=q[q.name==n]
        x=np.arange(1,4)+(-.055 if j==0 else .055)
        c.plot(x,v.q.values,marks[j]+'-',color=colors[j],ms=5.8,mec='white',mew=.6)
        c.vlines(x,v.low.values,v.high.values,color=colors[j],lw=1.5)
        c.vlines(x+.055,v.min_drop.values,v.max_drop.values,color=colors[j],lw=3,alpha=.4)
    c.set(ylim=(-1.,23),xlim=(.56,3.48),xticks=[1,2,3],
          xticklabels=['420–480','550–630','740–800'],xlabel='Rest-frame phase (days)',
          ylabel=r'Feature strength per unit $G$ flux, $Q$')
    c.set_title(r'(c)  H$\alpha$-region excess')
    key(c,loc='lower left',borderaxespad=.25)
    save(fig,'feature')
def rvfigure():
    fig,axes=plt.subplots(2,1,figsize=(3.38,2.86),sharex=True,gridspec_kw={'hspace':.24})
    arrays=[]
    for j,(n,(_,_,z,short)) in enumerate(SNe.items()):
        ax=axes[j]
        raw=rvs.parse_single_table(f'inputs/{short}_epoch.xml').to_table()
        ys=[];ws=[]
        for s in raw:
            if s['is_contaminated'] or s['normalisation_method']!=3: continue
            y,e=[np.ma.asarray(s[k],float).filled(np.nan) for k in ('flux','flux_error')]
            ys.append(np.where(np.isfinite(y+e)&(e>0),y,np.nan))
            ws.append(np.nanmedian(e[e>0])**-2)
        y=np.array(ys)
        w=np.array(ws)[:,None]
        bins=np.linspace(846,870,49);x=(bins[:-1]+bins[1:])/2
        y=np.nansum(y*w,axis=0)/np.sum(w*np.isfinite(y),axis=0)
        mean=np.array([np.nanmean(y[(rvs.wave>=l)&(rvs.wave<r)]) for l,r in zip(bins,bins[1:])])
        arrays.extend([[n,a,b] for a,b in zip(x,mean)])
        for center in np.array([850.036,854.444])*(1+z):
            ax.axvline(center,c='#463A63',ls='--',lw=.9)
        ax.axhline(1,c='#A7B0BB',ls=':',lw=.8)
        ax.step(x,mean,where='mid',color=colors[j],lw=1.)
        ax.set_xlim(846,870)
        lo,hi=min(mean),max(mean)
        ax.set_ylim(lo-.12*(hi-lo),hi+.45*(hi-lo))
        ax.text(.02,.92,labels[j]+'   ('+str(len(ys))+')',transform=ax.transAxes,
                fontsize=8.7,color=colors[j],va='top',bbox=dict(fc='white',ec='none',pad=.3))
    fig.text(-.026,.5,'Median-normalized flux',va='center',rotation=90,size=10)
    axes[1].set(xticks=np.arange(846,871,4),xlabel='Barycentric wavelength (nm)')
    pd.DataFrame(arrays,columns=['name','wave','flux']).to_csv('results/rvs_display.csv',index=False)
    save(fig,'rvs')
def main():
    shapes()
    rpfigure()
    rvfigure()
if __name__=='__main__':main()
