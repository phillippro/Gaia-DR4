"""Compare the response of residual offset treatments to known signals."""
from plots import *
def preservation():
    x=read('preserve_curve')
    f,(a,b)=plt.subplots(1,2,figsize=(7.4,2.65),gridspec_kw={'wspace':.32})
    tag(a,'A   Largest response change')
    a.axvspan(373.6,396.8,color=PALE,lw=0)
    a.axvline(385.2,color=G,ls=':',lw=.9)
    for rule,col,lab in [('partial',C,'Ordinary'),('preserve',T,'Keep 385.2 d')]:
        z=x[(x.method=='weighted')&(x.rule==rule)]
        a.plot(z.period.values,100*z.max_relative_response_change.values,c=col,label=lab)
        y=z[z.period==385.2].max_relative_response_change.iloc[0]*100
        a.scatter([385.2],[y],s=25,color=col,lw=.75,ec='white',zorder=5)
    a.set(xlim=(340,431),xticks=[340,365.25,385.2,410,430],ylim=(-2,56),yticks=[0,10,20,30,40,50],
             xlabel='Trial period (days)',ylabel='Change relative to fixed rule (%)')
    a.set_xticklabels(['340','365.25','385.2','410','430'])
    a.text(385.2,49.8,'Ordinary offset',ha='center',color=C,weight='bold',fontsize=7.85)
    a.text(385.2,13.8,'Keep 385.2 d',ha='center',color=T,weight='bold',fontsize=7.85,
           bbox={'fc':PALE,'ec':'none','pad':1.2})
    tag(b,'B   Gain from fitting an injected orbit','x')
    y=read('offset_injections').query("method=='weighted'")
    extra=read('preserve_injections').query("method=='weighted'")
    for i,alpha in enumerate([350,590]):
        vals=[y[(y.alpha==alpha)&(y.rule==j)].positive_share.iloc[0] for j in ['fixed','partial']]
        vals.append(extra[extra.alpha==alpha].positive_share.iloc[0])
        for j,(v,col,lab) in enumerate(zip(vals,[G,C,T],['Fixed','Ordinary','Keep 385.2 d'])):
            h=i+(j-1)*.225
            b.barh(h,v*100,color=col,height=.186)
            b.text(v*100+1.5 if i==0 else v*100-2,h,f'{v*100:.1f}%',va='center',
                   ha='left' if i==0 else 'right',color=col if i==0 else 'white',fontweight='bold',fontsize=7.45)
            if i==0:b.text(98,h,lab,ha='right',va='center',color=col,fontsize=7.5,fontweight='bold')
    b.set(yticks=[0,1],yticklabels=['350 μas','590 μas'],xlim=(0,100),xticks=[0,25,50,75,100],
          ylim=(1.44,-.43),xlabel='Trials with lower prediction RMS (%)')
    b.tick_params(axis='y',length=0)
    finish(f,'preservation')
if __name__=='__main__':preservation()
