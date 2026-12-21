exec(open('analyze.py').read().split('for p in [4.5')[0])
import matplotlib.pyplot as plt
P=np.unique(np.r_[np.arange(2,8.01,.025),4.5,5.69])
rows=[]
for p in P:
 d0=stats(p);rows.append([p,mass(p,d0['sv'][0]),mass(p,d0['u']),f.sf(d0['F'],4,n-10)])
pd.DataFrame(rows,columns=['P_yr','best_Mj','upper95_Mj','fixed_P_p']).to_csv('bounds.csv',index=False)
p,b,u,v=np.array(rows).T
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
ax.fill_between(p,u,9,color='#e2f2ef')
ax.plot(p,u,color='#087c74',lw=2,label='Conservative 95% upper bound')
ax.plot(p,b,color='#526978',ls='--',label='Best fit (not significant)')
ax.errorbar(5.69,2.36,xerr=.3,yerr=.17,c='#b53b1d',fmt='o',capsize=4,label='2009 timing minimum mass')
ax.scatter(4.5,2.18,marker='D',s=45,c='#c78d24',label='2008 timing minimum mass')
ax.set(xlim=(2,8),ylim=(0,8),xlabel='Orbital period (yr)',ylabel='Companion mass (Jupiter masses)')
ax.set_title('GD 66   /   Gaia DR4     •     Circular orbits',loc='left',fontweight='bold')
ax.grid(alpha=.14);ax.spines[['top','right']].set_visible(False);ax.legend(loc='upper left',frameon=False)
fig.savefig('GD66_limits.png',dpi=200)
