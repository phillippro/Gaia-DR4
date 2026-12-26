"""Render the analytic eccentricity check from the tabulated simulations."""
from plots import plt,tab,heading,decorate,export,TEAL,BLUE,RUST,PALE,GREY,marker,FuncFormatter,emdash
from paths import *
from tables import write,tr,num,gain

def graphic(g):
    fig=plt.figure(figsize=(6.82,2.61))
    a=fig.add_axes([.104,.209,.347,.629])
    b=fig.add_axes([.591,.209,.383,.629])
    for k,col,name in [('circular',BLUE,'Circular'),('earth',GREY,'0.0167'),('twice',TEAL,'0.0334'),('opposite',RUST,'Reversed')]:
        v=np.sort(g[k].values*1.e6);c=(.5+np.arange(len(v)))/len(v)
        a.plot(v,100*c,color=col,lw=1.55,ls={'earth':':','opposite':'--'}.get(k,'-'),label=name)
    a.set_xlabel('Power left (parts per million)')
    a.set_ylabel('Cumulative fraction (%)')
    a.set_xscale('log');a.set_ylim(-1.8,102)
    a.set_xticks([.1,1,10,100,1000]);a.set_xlim(.093,2800)
    a.xaxis.set_major_formatter(FuncFormatter(emdash));a.minorticks_off()
    a.set_yticks([0,25,50,75,100])
    a.legend(ncol=1,loc='upper left',fontsize=7.,handlelength=1.55,handletextpad=.36,frameon=True,edgecolor='none',framealpha=.91,borderpad=.28)
    a.grid(axis='x',lw=.48)
    heading(a,'Synthetic offset after a fit','a',1.095)
    b.axhline(.0334,color=RUST,lw=.85,ls='--');b.axvline(0.,color=RUST,lw=.85,ls='--')
    b.scatter(g.phase_days,g.e,s=12,color=TEAL,edgecolor='white',lw=.33,alpha=.63,zorder=3)
    b.scatter([0.],[.0334],s=48,marker='D',color=RUST,ec='white',lw=.7,zorder=5)
    b.set_xlim(-11.4,9.5);b.set_ylim(.0301,.03654)
    b.set_xticks([-10,-5,0,5]);b.set_yticks([.031,.032,.033,.034,.035,.036])
    b.set_xlabel('Epoch relative to perihelion (days)')
    b.set_ylabel('Fitted eccentricity')
    heading(b,'Free eccentricity and epoch','b',1.095)
    for p in [a,b]:decorate(p)
    export(fig,'harmonic','The apparent eccentricity of an annual scan offset')

def main():
    d=tab('annual_harmonics');g=d[d.field==0]
    graphic(g)
    rows=[]
    for f,x in d.groupby('field'):
        label=['Both','Field 1','Field 2'][int(f)]
        row=[num(x[k].median()*1.e6,2) for k in ['circular','earth','twice','opposite','twice_fixed','free']]
        rows.append(tr(label,len(x),*row,num(x.e.median(),5),gain(x.phase_days.median(),2)))
    write('harmonic',rows)
if __name__=='__main__':main()
