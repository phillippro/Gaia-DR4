"""A common diagnostic for the three historical controls with Gaia orbits."""
from plots import *
def main():
    d=read('nss_orbits')
    fig,(a,b)=plt.subplots(1,2,figsize=(7.18,2.56),sharey=True,gridspec_kw={'wspace':.19,'width_ratios':[1.27,1.]})
    tag(a,'A   Gain from the full orbit','x')
    tag(b,'B   Fitted amplitude fraction','x')
    a.set(xlim=(-290,290),xticks=[-250,-125,0,125,250],xlabel='Reduction in prediction RMS (µas)')
    b.set(xlim=(-.06,1.09),xticks=[0,.25,.5,.75,1],xlabel='Fraction of the catalogue orbit')
    b.set_xticklabels(['0','0.25','0.5','0.75','1.0'])
    a.axvline(0,color=G,lw=.9)
    b.axvline(1,color=G,lw=.9,ls=':')
    for ax in (a,b):
        ax.set_ylim(2.46,-.46)
        ax.axhspan(.52,1.48,color='#F2F6F8',lw=0,zorder=-3)
        ax.tick_params(axis='y',length=0)
    labels=[]
    for i,hip in enumerate([112724,68895,83000]):
        s=d[d.hip_id==hip]
        labels.append(f'HIP {hip}\n{s.period.iloc[0]:.2f} d')
        for m,shape,dy in [('median','o',-.145),('weighted','D',.145)]:
            x=s[s.method==m].set_index('model')
            for axis,q in [(a,'fixed_gain'),(b,'scale')]:
                x0,x1=x.loc['raw',q],x.loc['visits',q]
                axis.plot([x0,x1],[i+dy,i+dy],color=M,lw=1.4,zorder=2)
                for v,col in [(x0,C),(x1,T)]:
                    axis.scatter(v,i+dy,c=col,s=45 if shape=='o' else 37,marker=shape,zorder=3,lw=.7,ec='white')
    a.set_yticks([0,1,2]);a.set_yticklabels(labels,ha='right',color=N)
    handles=[Line2D([0],[0],label=t,ls='none',marker=k,color=c,ms=6) for t,c,k in
             [('Uncorrected',C,'s'),('Externally corrected',T,'s'),('Median CCDs',G,'o'),('Weighted CCDs',G,'D')]]
    fig.legend(handles=handles,ncol=4,loc='upper center',bbox_to_anchor=(.5,-.105),columnspacing=1.85)
    finish(fig,'historical_controls')
if __name__=='__main__':main()
