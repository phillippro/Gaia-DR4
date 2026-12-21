import numpy as np,pandas as pd,matplotlib.pyplot as plt
f,ax=plt.subplots(1,2,figsize=(9,2.9),layout='constrained')
x=pd.read_csv('rvorders.csv').query("typ=='star' and c>.3 and sm==1.5 and flat==1")
for a,j,lab in zip(ax,[0,2],['July 2023 minus March 2025','July 2025 minus March 2025']):
 for arm,c,name in [(1,'#008273','Green'),(3,'#b64339','Red')]:
  b=x[x.arm==arm].pivot(index='k',columns='j',values='rv').dropna()
  y=b[j]-b[1];ix=b.index+(0 if arm==1 else 30)
  a.scatter(ix,y,color=c,s=14,label=name)
  a.hlines(y.median(),ix.min(),ix.max(),colors=c)
 a.set(title=lab,xlabel='Order index (red offset by 30)',ylabel='Relative RV (m/s)')
 a.axhline(0,lw=.7,ls=':',color='#566878');a.spines[['top','right']].set_visible(False)
ax[0].legend(frameon=False,ncol=2,fontsize=8)
f.savefig('KPF_orders.png',dpi=165)
