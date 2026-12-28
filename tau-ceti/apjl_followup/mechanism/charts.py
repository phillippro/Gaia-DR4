"""Vector figures from published astrometry, measured CCD windows and sensitivity trials."""
from scans import *
from external import matrix,huber
from matplotlib import pyplot as plt,colors,ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
import matplotlib as mpl
import datetime
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'pdf.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,
    'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.width':.55,'ytick.major.width':.55,
    'axes.labelpad':3.5,'xtick.major.pad':3,'ytick.major.pad':3,'axes.unicode_minus':True,
    'axes.formatter.useoffset':False,'legend.frameon':False,'lines.solid_capstyle':'round',
    'mathtext.fontset':'dejavusans','xtick.labelsize':7.8,'ytick.labelsize':7.8})
INK='#162E46';SOFT='#50677E';TEAL='#00756F';ORANGE='#BC471E';BLUE='#275F9F'
GRAY='#95A8B8';LIGHT='#DAE6EB';GOLD='#D99927'
plt.rcParams.update({'text.color':INK,'axes.labelcolor':INK,'xtick.color':SOFT,
        'ytick.color':SOFT,'axes.edgecolor':'#91A5B5'})
FIG=M/'figures'
FIG.mkdir(exist_ok=True)
def write(fig,name):
    fig.savefig(FIG/(name+'.pdf'),metadata={'Creator':'Gaia DR4 AL study','CreationDate':None,'ModDate':None})
    plt.close(fig)
    print(name,flush=True)
def stage(ax,zero=True,xgrid=False):
    ax.set_axisbelow(True)
    ax.grid(axis='both' if xgrid else 'y',lw=.46,color=LIGHT)
    if zero:ax.axhline(0,color='#90A6BA',lw=.76,zorder=.9)
def title(ax,label,word,y=1.055):
    ax.text(0,y,label,color=TEAL,fontsize=9.2,fontweight='bold',ha='left',va='bottom',transform=ax.transAxes)
    ax.text(.069,y,word,color=INK,fontsize=9.2,fontweight='bold',ha='left',va='bottom',transform=ax.transAxes)
def field_data():
    t=load('stars')
    q=load('levels').query('selection=="sat"').merge(t[['sid','role','G','g_model','nu']],on='sid')
    return q[(q.role=='field')&(q.G<5)],q.query('sid==0').iloc[0]

def cameras():
    q,tau=field_data()
    x=np.linspace(1.94,4.975,200)
    U=matrix(q.g_model,q.nu)
    X=matrix(x,np.full(len(x),tau.nu))
    ytick=np.array([-20.,-3.,-.6,0,.6,3.,10.])
    def f(a):return np.arcsinh(a/.2)
    for name,letters in [('response','ef'),('fields','ab')]:
        fig,axes=plt.subplots(1,2,figsize=(7.35,2.54))
        fig.subplots_adjust(left=.089,bottom=.191,top=.774,right=.981,wspace=.21)
        for j,(ax,key,c) in enumerate(zip(axes,['first','second'],[BLUE,TEAL])):
            title(ax,letters[j],['Preceding field','Following field'][j],1.205)
            stage(ax)
            ax.axvspan(2.81,3.81,color=TEAL,alpha=.078,zorder=0,lw=0)
            ax.set_ylim(f(-31),f(13))
            ax.set_yticks(f(ytick),[('%g'%s).replace('-','−') for s in ytick])
            ax.set_xlim(1.81,5.22)
            ax.set_xticks(np.arange(2,5.01,.5))
            ax.set_xlabel(r'Image-fit magnitude $g$')
            if not j:ax.set_ylabel('Fitted AL offset (mas)')
            inside=q.g_model<5.1
            for keep,mark,size in [(inside,'o',6.),(~inside,'>',17.)]:
                ax.scatter(np.minimum(q.g_model[keep],5.14),f(q[key][keep]/1.e3),s=size,marker=mark,lw=0,alpha=.55,color=GRAY,zorder=2)
            for typ,style,size in [(4,'--',1.15),(5,'-',1.75)]:
                b=huber(U[:,:typ],q[key].values)
                val=X[:,:typ]@b
                if typ==5:
                    cur=load('curvature_main').query('label=="field" and quantity==@key').iloc[0]
                    np.testing.assert_allclose([b[-1]],[cur.coefficient],rtol=2.e-6)
                ax.plot(x,f(val/1.e3),style,color=c if typ==5 else INK,lw=size,zorder=3)
            ax.scatter(tau.g_model,f(tau[key]/1.e3),s=85,marker='*',fc=ORANGE,ec='white',lw=.65,zorder=5)
            items=[Line2D([],[],marker='o',ls='',ms=4,color=GRAY,label='391 stars'),
                   Line2D([],[],ls='--',lw=1.15,c=INK,label='Line'),
                   Line2D([],[],ls='-',lw=1.65,c=c,label='Quadratic'),
                   Line2D([],[],ls='',marker='*',ms=7,c=ORANGE,label=r'$\tau$ Ceti')]
            ax.legend(handles=items,loc='lower left',bbox_to_anchor=(-.006,1.012),ncol=4,handlelength=1.65,
                    handletextpad=.34,borderaxespad=0,borderpad=0,columnspacing=.73,fontsize=7.55)
        write(fig,name)

def maps():
    a=load('detector_maps').query('version=="main" and stage=="range" and subset=="both"')
    fig,axes=plt.subplots(1,2,figsize=(7.15,2.99))
    fig.subplots_adjust(left=.076,right=.973,top=.867,bottom=.29,wspace=.158)
    cmap=colors.LinearSegmentedColormap.from_list('residual',['#184E85','#4E87B8','#F7F9F8','#D9825D','#AE3922'])
    for j,ax in enumerate(axes):
        t=a[a.fov==j+1]
        title(ax,'ab'[j],['Preceding field','Following field'][j])
        z=t.pivot(index='row',columns='af',values='m')
        ax.set_aspect('auto')
        m=ax.pcolormesh(np.arange(10)+.5,np.arange(8)+.5,z.values,cmap=cmap,vmin=-500,vmax=500,
                      edgecolors='white',linewidth=.6,rasterized=False)
        ax.set_yticks(np.arange(1,8));ax.set_ylim(7.5,.5)
        ax.set_xticks(np.arange(1,10));ax.set_xlabel('Astrometric field strip')
        if j==0:ax.set_ylabel('CCD row')
        ax.tick_params(length=0)
        for spine in ax.spines.values():spine.set_visible(False)
        for u in t.itertuples():
            val=int(round(u.m))
            ax.text(u.af,u.row,('%d'%val).replace('-','−'),fontsize=6.55,color='white' if abs(u.m)>238 else INK,
                    ha='center',va='center')
        ax.text(9,4,'×',color=GRAY,ha='center',va='center',fontsize=9.5)
    cb=fig.colorbar(m,cax=fig.add_axes([.124,.063,.335,.042]),orientation='horizontal',ticks=[-500,-250,0,250,500])
    cb.ax.tick_params(labelsize=7.4)
    cb.outline.set_visible(False)
    fig.text(.514,.065,r'Relative AL offset ($\mu$as)',fontsize=8.45)
    write(fig,'map')

def tau():
    a=load('tau_track').query('method=="median"')
    t=a.query('recipe=="raw"').copy()
    b=a.query('recipe=="combined"').copy()
    assert np.array_equal(t.transit_id.values,b.transit_id.values)
    f,axes=plt.subplots(2,1,figsize=(7.15,3.63),sharex=True)
    f.subplots_adjust(left=.104,right=.977,top=.875,bottom=.137,hspace=.396)
    for k,(ax,u) in enumerate(zip(axes,[t,b])):
        title(ax,'ab'[k],['Before correction','After correction from other stars'][k],1.064)
        for j,c,mark in [(1,BLUE,'o'),(2,TEAL,'s')]:
            v=u[u.field==j]
            ax.scatter(v.year,v.residual/1.e3,s=19,fc=c,ec='white',lw=.43,zorder=4,marker=mark)
        ax.scatter(u.year,u.projected_orbit/1.e3,s=26,marker='_',linewidth=1.35,color=ORANGE,zorder=5)
        stage(ax)
        ax.set_xlim(2014.82,2020.18)
        ax.set_ylim(-1.13,1.13)
        ax.set_yticks([-.8,-.4,0,.4,.8])
        ax.set_ylabel('AL residual (mas)')
        info=['Preceding','Following','385.2 d model']
        handles=[Line2D([],[],ls='',marker=m,color=c,ms=size,label=l) for c,m,size,l in zip([BLUE,TEAL,ORANGE],['o','s','_'],[4,4,8],info)]
        if k==0:ax.legend(handles=handles,loc='lower right',bbox_to_anchor=(1.,1.058),ncol=3,fontsize=7.6,
            handletextpad=.38,borderpad=0,handlelength=1.0,columnspacing=1.)
        print('AL range',u.residual.min(),u.residual.max(),u.year.min(),u.year.max())
        assert (abs(u.residual)<1130).all() and u.year.between(2014.82,2020.18).all()
    axes[-1].set_xlabel('Julian year')
    write(f,'target')
if __name__=='__main__':
    cameras()
    maps()
    tau()
