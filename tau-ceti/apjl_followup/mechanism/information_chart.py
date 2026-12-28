"""Window sensitivity to the empirical core mask using unsaturated reference images."""
from charts import *

def information_figure():
    d=load('information_curve')
    x=d.g.to_numpy()
    fig,axes=plt.subplots(1,2,figsize=(7.12,2.59))
    fig.subplots_adjust(left=.09,bottom=.202,top=.746,right=.982,wspace=.31)
    for j,ax in enumerate(axes):
        title(ax,'ab'[j],['Samples lost to the mask','AL uncertainty from the fit'][j],1.235)
        stage(ax,zero=False)
        ax.axvspan(2.81,3.81,color=TEAL,alpha=.067,zorder=0,lw=0)
        ax.axvline(3.30,color=ORANGE,lw=.8,ls=(0,(2,2)))
        for field,label,c,ls in [('1','Preceding',BLUE,'-'),('2','Following',TEAL,'--')]:
            y=d[('lost' if not j else 'median')+field].to_numpy()
            if j:
                ax.fill_between(x,d['lo'+field].to_numpy(),d['hi'+field].to_numpy(),lw=0,color=c,alpha=.22)
            ax.plot(x,y,lw=1.62,c=c,label=label,ls=ls)
            ax.plot(3.3,np.interp(3.3,x,y),marker='o' if field=='1' else 's',mec='white',mew=.45,ms=5.4,c=c)
        ax.set_xlim(1.95,6.07)
        ax.set_xticks([2,3,4,5,6])
        ax.set_xlabel('Simulated magnitude $g$')
        ax.set_ylabel(['Median sample count','Masked / full uncertainty'][j])
        ax.set_ylim((-.5,27.9) if not j else (.96,3.04))
        if j:ax.set_yticks([1.,1.5,2.,2.5,3.])
        ax.legend(ncol=2,loc='lower left',bbox_to_anchor=(0.,1.035),borderpad=0,borderaxespad=0,columnspacing=1.1,handletextpad=.45,fontsize=8)
    write(fig,'sensitivity')
if __name__=='__main__':information_figure()
