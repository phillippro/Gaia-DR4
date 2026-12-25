"""Draw all three paper figures directly from measured images and orbit samples."""
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle, Ellipse
from matplotlib.ticker import MultipleLocator, FormatStrFormatter, MaxNLocator
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from projection import DATA, WORK, ROOT, CASES, FORECAST, read, inputs, polar, load_draws, relative

OUT=ROOT/"paper/figures"
COL={"H":"#00746e","L":"#bf4b15","W":"#4a579a","S":"#737782"}
STYLE={"H":"-","L":"--","W":(0,(1.5,1.7)),"S":"-."}
INK="#172433"
LABEL={"H":"H   Remeasured H2","L":"L   Published positions","W":"W   SPHERE withheld","S":"S   Angle substituted"}
mpl.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,
 "axes.labelsize":9,"font.size":8,"axes.titlesize":9.6,"axes.titleweight":"semibold",
 "text.color":INK,"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,"axes.edgecolor":INK,
 "axes.linewidth":.7,"lines.linewidth":1.4,"pdf.fonttype":42,"mathtext.fontset":"dejavusans",
 "xtick.major.size":3,"ytick.major.size":3,"xtick.major.width":.7,"ytick.major.width":.7,
 "axes.titlepad":6,"legend.frameon":False,"legend.fontsize":8,"axes.axisbelow":True})


def finish(fig,name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT/(name+".pdf"),dpi=360,facecolor="white",
                metadata={"CreationDate":None,"ModDate":None,"Title":"HD 4113 — "+name})
    plt.close(fig)


def field():
    p=read(WORK/"sphere/classical/check.json")["results"]["all"]
    with np.load(WORK/"sphere/classical/sky.npz") as f:
        im=gaussian_filter(f["image"],1.)
        scale=float(f["grid_mas"])
    yy,xx=np.indices(im.shape)
    r=scale*np.hypot(yy-len(im)//2,xx-len(im)//2)
    peak=im[(r>470)&(r<600)].max()
    np.testing.assert_allclose(peak,p["peak"])
    half=len(im)*scale/2
    fig,(a,b)=plt.subplots(1,2,figsize=(7.05,3.47))
    fig.subplots_adjust(left=.094,right=.985,bottom=.148,top=.895,wspace=.285)
    for ax,title in zip([a,b],["a   Full annulus search","b   July 2016 position"]):
        ax.set_title(title,loc="left")
        ax.set(xlabel="East offset (mas)",ylabel="North offset (mas)")
        ax.set_facecolor("#120f25")
        ax.imshow(np.where((r>365)&(r<681),im/peak,np.nan),extent=[-half,half,-half,half],
                  origin="lower",vmin=-.35,vmax=1,cmap="magma",interpolation="bilinear")
        ax.set_aspect("equal")
    a.set(xlim=(675,-675),ylim=(-675,675),xticks=[600,300,0,-300,-600],yticks=[-600,-300,0,300,600])
    for rad in [470,600]:
        a.add_patch(Circle((0,0),rad,edgecolor="white",fill=False,ls=(0,(4,3)),lw=.7,alpha=.9))
    a.plot(0,0,"*",color="white",ms=6)
    a.text(0,-110,"A",color="white",ha="center",fontsize=9)
    aqua="#66ffff"
    a.add_patch(Rectangle((250,322),186,186,fill=False,edgecolor=aqua,lw=1.1))
    a.annotate("C",xy=(250,322),xytext=(142,210),color=aqua,fontsize=9,weight="bold",
               arrowprops={"arrowstyle":"-","color":aqua,"lw":.8})
    b.set(xlim=(436,250),ylim=(322,508),xticks=[280,320,360,400],yticks=[340,380,420,460,500])
    classical=(p["east_mas"],p["north_mas"])
    h=inputs("H")["xy"][0]
    old=inputs("L")["xy"][1]
    b.plot(*old,marker="+",color=aqua,ms=11,mew=1.35)
    b.plot(*classical,marker="o",mec="white",ms=13,mew=1.2,mfc="none")
    b.plot(*h,marker="D",mec="#18152d",ms=4,mew=.8,mfc="#18152d")
    for pt,loc,name,col in [(classical,(341,482),"Classical ADI   38.16°","white"),
                            (old,(343,348),"Published H2   41.30°",aqua)]:
        b.annotate(name,xy=pt,xytext=loc,ha="center",va="center",color=col,weight="semibold",
                    fontsize=8.3,bbox=dict(boxstyle="round,pad=0.24",fc="#140e25",ec="none",alpha=.86),
                    arrowprops=dict(arrowstyle="-",lw=.95,color=col,shrinkB=8))
    finish(fig,"field")


def years(t):
    return 2000+(np.asarray(t)-2451545.)/365.25


def lines(cases=CASES):
    return [Line2D([],[],ls=STYLE[k],lw=1.65,color=COL[k],label=LABEL[k]) for k in cases]


def tracks():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.05,3.36))
    fig.subplots_adjust(left=.083,right=.987,bottom=.263,top=.903,wspace=.263)
    x=np.linspace(2015.3,2028.,170)
    jd=(x-2000)*365.25+2451545.
    for k in ("W","L","H"):
        # Reduce memory and retain the same draws for every plotted date.
        d=load_draws(k,step=6)
        pred=np.concatenate([relative(d,tt) for tt in np.array_split(jd,8)],axis=1)
        rho,pa=polar(pred)
        for ax,val in [(a,pa),(b,rho)]:
            q=np.percentile(val,[16,50,84],axis=0)
            ax.fill_between(x,q[0],q[2],color=COL[k],alpha=.13,lw=0)
            ax.plot(x,q[1],ls=STYLE[k],lw=1.4,color=COL[k])
    with (DATA/"sphere.tsv").open() as fh:
        rows=[q for q in csv.DictReader(fh, delimiter="\t") if q["use"]!="tentative"]
    for r in rows:
        check=r["use"]!="orbit"
        c=INK if check else COL["H"]
        for ax,y,err in [(a,"pa","e_pa"),(b,"rho","e_rho")]:
            suff="_deg" if y=="pa" else "_mas"
            ax.errorbar(years(float(r["mjd_utc"])+2400000.5),float(r[y+suff]),float(r[err+suff]),
                        fmt="v" if check else "o",ms=4,capsize=2,elinewidth=.75,mew=.85,
                        mfc="white" if check else c,ecolor=c,mec=c,zorder=5)
    for j in range(2):
        xx=years(inputs("L")["days"][j])
        for ax,y,dy in [(a,[41.2,41.3][j],[.6,.4][j]),(b,[513.,535.][j],[6.,3.][j])]:
            ax.errorbar(xx,y,dy,fmt="s",ms=5.7,capsize=2,elinewidth=.86,mew=.88,mfc="none",
                        ecolor=COL["L"],mec=COL["L"],zorder=6)
    g=inputs("W")
    rho,pa=polar(np.array(g["xy"]))
    for ax,val in [(a,pa),(b,rho)]:
        ax.scatter(years(g["days"]),val,marker="*",s=46,c=INK,linewidth=.5,zorder=6)
        ax.set(xlabel="Julian year",xlim=(2014.65,2028.4),xticks=[2016,2019,2022,2025,2028])
        ax.grid(axis="y",color="#d7e1e7",lw=.5)
        ax.ticklabel_format(useOffset=False,style="plain",axis="x")
    a.set(ylabel="Position angle (deg)",ylim=(35.25,42.6),yticks=[36,37,38,39,40,41,42])
    a.set_title("a   Direction on the sky",loc="left")
    b.set(ylabel="Separation (mas)",ylim=(475,837),yticks=np.arange(500,851,50))
    b.set_title("b   Separation from A",loc="left")
    fig.legend(handles=lines(),ncol=3,loc="lower center",bbox_to_anchor=(.51,.059),
               handlelength=2.6,columnspacing=1.75)
    pts=[("o","H2",COL["H"],COL["H"]),("s","Published",COL["L"],"none"),
         ("v","K1 and J3 checks",INK,"white"),("*","GRAVITY",INK,INK)]
    fig.legend(handles=[Line2D([],[],marker=s,ls="",mfc=fc,mec=c,ms=5.5,label=t) for s,t,c,fc in pts],
               ncol=4,loc="lower center",bbox_to_anchor=(.51,-.005),columnspacing=1.2,handletextpad=.25)
    finish(fig,"tracks")


def poles():
    fig=plt.figure(figsize=(7.05,5.06))
    upper=fig.add_gridspec(1,3,left=.067,right=.978,bottom=.619,top=.925,
                           wspace=.39,width_ratios=[1.,1.,1.04])
    lower=fig.add_gridspec(1,3,left=.075,right=.975,bottom=.159,top=.418,wspace=.36)
    axs=[fig.add_subplot(upper[j]) for j in range(3)]
    for ax,field,edge,step,label,title in [
        (axs[0],"i_C",(81,98),.10,r"$i_{\rm C}$ (deg)","a   Outer pole"),
        (axs[1],"mutual",(0,180),1.0,r"$I_{\rm bC}$ (deg)","b   Mutual tilt")]:
        for k in ("W","L","H"):
            vals=load_draws(k)[field]
            bases=np.arange(edge[0],edge[1]+step,step)
            n,x=np.histogram(vals,bins=bases)
            dens=gaussian_filter1d(n.astype(float),1.4)/(len(vals)*step)
            center=(x[1:]+x[:-1])/2.
            ax.plot(center,dens,color=COL[k],ls=STYLE[k],lw=1.4)
            ax.fill_between(center,0,dens,color=COL[k],alpha=.09)
        ax.axvline(90,ls=(0,(3,3)),lw=.9,c="#777984",zorder=0)
        ax.set(xlabel=label,xlim=edge,ylim=(0,None),yticks=[])
        ax.set_title(title,loc="left")
    axs[0].set_xticks([82,86,90,94,98])
    axs[0].set_ylabel("Posterior density")
    axs[1].set_xticks([0,45,90,135,180])
    ax=axs[2]
    for k in ("H","L"):
        v=relative(load_draws(k),[FORECAST])[:,0]
        ctr=np.median(v,axis=0)
        ev,axes=np.linalg.eigh(np.cov(v.T))
        angle=np.rad2deg(np.arctan2(axes[1,1],axes[0,1]))
        for prob,opacity in [(.95,.13),(.68,.27)]:
            diameters=2*np.sqrt(-2*np.log(1-prob)*ev[::-1])
            ax.add_patch(Ellipse(ctr,*diameters,angle=angle,fc=COL[k],ec="none",alpha=opacity))
            ax.add_patch(Ellipse(ctr,*diameters,angle=angle,fc="none",ec=COL[k],lw=.82,ls=STYLE[k]))
        ax.plot(*ctr,"o",color=COL[k],ms=3.1)
        ax.annotate(k,ctr,xytext=((27,-3) if k=="H" else (-33,-3)),textcoords="offset points",
                    ha="center",color=COL[k],fontsize=9,weight="bold")
    ax.set(xlim=(503,489.8),ylim=(616.4,629.6),xlabel="East (mas)",ylabel="North (mas)",
           xticks=[502,498,494,490],yticks=[618,622,626])
    ax.set_aspect("equal")
    ax.grid(color="#d7e1e7",lw=.48)
    ax.set_title("c   15 August 2027",loc="left")
    fig.legend(handles=lines(),ncol=3,loc="center",bbox_to_anchor=(.51,.494),
               columnspacing=1.5,handlelength=2.6)
    # One H example chosen from the averaged paths before inspecting the direct integration.
    sec=np.loadtxt(ROOT/"results/libration_H.tsv",skiprows=1)
    full=np.loadtxt(ROOT/"results/example_H.tsv",skiprows=1)
    titles=[r"d   Eccentricity $e_{\rm b}$",r"e   Tilt $I_{\rm bC}$ (deg)",r"f   Periapse $g_{\rm b}$ (deg)"]
    ref=[.10,None,90. if np.median(sec[:,3])>0 else -90.]
    dots="#882255"
    for j in range(3):
        axis=fig.add_subplot(lower[j])
        axis.set_title(titles[j],loc="left",fontsize=9.1)
        axis.set(xlim=(1,0),xticks=[1,.75,.5,.25,0],xlabel="Lookback time (Myr)")
        axis.xaxis.set_major_formatter(FormatStrFormatter("%g"))
        if ref[j] is not None:
            axis.axhline(ref[j],color="#747983",ls=(0,(3,2)),lw=.85)
        axis.plot(sec[:,0]/1e6,sec[:,j+1],color=COL["H"],lw=1.12)
        axis.plot(full[::20,0]/1e6,full[::20,j+4],"o",ms=2.25,mew=0,mfc=dots)
        if j==0:
            axis.set(ylim=(0,1),yticks=[0,.25,.5,.75,1])
        elif j==1:
            axis.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        else:
            axis.set(ylim=(ref[2]-60,ref[2]+60),yticks=ref[2]+np.arange(-60,61,30))
        axis.margins(y=.08)
    handles=[Line2D([],[],lw=1.25,color=COL["H"],label="One H trajectory, averaged"),
             Line2D([],[],linestyle="",marker="o",ms=4,mew=0,mfc=dots,label="Direct integration, same initial orbit")]
    fig.legend(handles=handles,ncol=2,loc="center",bbox_to_anchor=(.51,.034),
               columnspacing=1.7,handlelength=2.4)
    finish(fig,"poles")


if __name__=="__main__":
    field()
    tracks()
    poles()
