"""Wider period interval and RV phase sensitivity."""
from plots import *
def main():
    d=read('band_curves')
    f=read('band_disks')
    fig,(a,b)=plt.subplots(1,2,figsize=(7.33,2.53),gridspec_kw={'wspace':.31})
    for ax in (a,b):
        ax.axvspan(373.6,396.8,fc=PALE,lw=0)
        ax.axvline(365.25,c=M,ls=':',lw=.95)
        ax.set(xlim=(310,410),xticks=[310,335,365.25,385.2,410],xlabel='Orbital period (days)')
        ax.set_xticklabels(['310','335','365.25','385.2','410'])
    tag(a,'A   Gaia predictions at 590 µas')
    a.axhline(0,c=G,lw=.85)
    for label,tag0,col,marker in [('Median','median_visits',T,'o'),('Weighted','weighted_visits',C,'D')]:
        t=d[(d.tag==tag0)&(d.alpha==590)]
        a.plot(t.days.values,(t.upper-t.reference).values,color=col,label=label,lw=1.7)
        z=t.loc[t.upper.idxmin()]
        a.scatter(z.days,z.upper-z.reference,s=33,marker=marker,c=col,ec='white',lw=.8,zorder=4)
    a.set(ylabel='Change in RMS (µas)',ylim=(-12,179),yticks=[0,40,80,120,160])
    a.legend(loc='lower center',bbox_to_anchor=(.50,-.43),ncol=2,columnspacing=1.15)
    tag(b,'B   Pointwise Lick bounds')
    b.plot(f.days.values,f.K95_max.values,c=G,lw=1.25,ls='--',label='Max. of six')
    b.plot(f.days.values,f.K95.values,c=B,lw=1.75,label='Standard')
    b.axhline(5,color=C,ls=':',lw=1.2)
    b.set(ylabel='Velocity bound (m/s)',ylim=(0,7.4),yticks=[0,1,2,3,4,5,6,7])
    b.legend(loc='lower center',bbox_to_anchor=(.5,-.43),ncol=2,columnspacing=1.15)
    finish(fig,'wide_period')
if __name__=='__main__':main()
