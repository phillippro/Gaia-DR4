import numpy as np,pandas as pd, matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FuncFormatter
from matplotlib.font_manager import FontProperties
cn=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
d=pd.read_csv('grid.csv')
colors=['#1363a4','#14a79e','#8350af','#ce491f','#967113']
fig,axs=plt.subplots(2,1,figsize=(9.3,8.5))
fig.subplots_adjust(left=.105,right=.97,bottom=.088,top=.87,hspace=.39)
fig.text(.07,.953,'GD 133   /   Gaia DR4',fontsize=17,color='#133650',weight='bold')
fig.text(.97,.958,'伴星质量与轨道周期',fontproperties=cn,fontsize=16,color='#133650',ha='right')
for j,(ax,key,title) in enumerate(zip(axs,['upper95','M90'],['A    给定周期和偏心率的保守 95% 质量上限','B    盲搜达到 90% 检出率所需的质量'])):
 ax.set_xscale('log');ax.set_yscale('log')
 ax.set_xlim(.3,10);ax.set_ylim((.65,320) if not j else (.6,17))
 ax.axvspan(5.119,10,color='#ecf0f4');ax.axvline(1,ls=':',color='#555a65',lw=1.1)
 for (e,g),col in zip(d.groupby('e'),colors):
  ax.plot(g.P_yr,g[key],color=col,lw=2.3 if e==.863 else 1.6,marker='.',ms=4,label=f'e = {e:g}')
 ax.set_title(title,loc='left',fontproperties=cn,fontsize=13,pad=9,color='#173d56')
 ax.set_ylabel('伴星质量（木星质量）',fontproperties=cn,fontsize=11)
 ax.set_xticks([.3,.5,.7,1,1.5,2,2.94,4,5,7,10])
 ax.set_yticks([1,2,3,5,10,20,32,100,250] if not j else [1,2,3,5,10,15])
 for a in [ax.xaxis,ax.yaxis]:a.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'));a.set_minor_locator(FixedLocator([]))
 ax.grid(color='#dce4ea',lw=.6);ax.set_axisbelow(True);ax.spines[['right','top']].set_visible(False)
 ax.tick_params(length=0,pad=6,labelsize=10)
 ax.text(6.85,230 if not j else 13,'超过观测跨度',ha='center',fontproperties=cn,fontsize=9,color='#546274')
 if not j:
  ax.scatter(2.94,32.05,marker='*',s=170,c='#c73816',zorder=5)
  ax.text(2.72,30,'脉动计时下限',fontproperties=cn,color='#b43913',ha='right')
  ax.text(1.08,182,'一年视差简并',fontproperties=cn,color='#455467')
  ax.annotate('',xy=(1,315),xytext=(1,95),arrowprops=dict(arrowstyle='->',color=colors[0],lw=1.8))
 else:
  ax.set_xlabel('轨道周期（年）',fontproperties=cn,fontsize=12)
axs[0].legend(ncol=5,frameon=False,bbox_to_anchor=(.5,1.13),loc='lower center',fontsize=10)
fig.savefig('GD133_limits.png',dpi=220)
