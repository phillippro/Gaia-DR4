import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(10.4,3.5),layout='constrained')
text=open('epoch.py').read().split(' out.append')[0].replace("glob.glob('[0-9]*.csv')","glob.glob('1132*.csv')+glob.glob('3429*.csv')")
for k in [0,1]:
 exec(text.replace('Q=np.linalg.qr(X)[0]', 'X=np.c_[X,s*u*u,b*u*u];Q=np.linalg.qr(X)[0]' if k else 'Q=np.linalg.qr(X)[0]')+"""
 print(k,row)
 ax=axs[int(file.startswith('34'))]
 ax.plot(P,v/(y@y),color=['#03685f','#bb592b'][k],label=['5 parameters','+ acceleration'][k])
 ax.set(xscale='log',title=file[:-4],xlabel='Trial period (days)',ylim=(0,.55),xticks=[60,200,600,1600,3200])
 ax.set_xticklabels([60,200,600,1600,3200]);ax.grid(alpha=.2)
 ax.spines[['right','top']].set_visible(False)
""")
axs[0].set_ylabel('Fraction of residual power fitted')
axs[0].legend(frameon=False)
fig.savefig('scan.png',dpi=180)
