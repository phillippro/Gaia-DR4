import matplotlib.pyplot as plt,numpy as np
def get(m,tag='base'):return np.vstack([np.load(f'{m}_{s}_{tag}.npz')['a'] for s in (15,42)])
A=get(1);B=get(1,'rvonly');F=get(4)
navy='#18395b';teal='#00786b';rust='#ba522e'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aabbcc','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
fig,ax=plt.subplots(2,2,figsize=(10,7.1),layout='constrained')
rv=np.loadtxt('Zucker2004.tsv',skiprows=37);t=rv[:,1]-2452500;v=(rv[:,2]-42.5)*1000
np.savetxt('CORALIE_A.csv',np.c_[rv[:,1],rv[:,2]],fmt=['%.5f','%.3f'],delimiter=',',header='JD,RVA_km_s',comments='')
P,e,w,ph,K,g,b=A[::120,:7].T[:,:,None];tt=np.linspace(t.min(),t.max(),550)
M=2*np.pi*(tt/P-ph);E=M+.85*e*np.sign(np.sin(M))
for _ in range(12):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
model=g+b*tt/365.25+K*((1-e*e)*np.cos(E)*np.cos(w)-np.sqrt(1-e*e)*np.sin(E)*np.sin(w))/(1-e*np.cos(E))
a=ax[0,0];l,m,h=np.percentile(model,[16,50,84],axis=0);a.fill_between(tt+2500,l,h,color=teal,alpha=.19);a.plot(tt+2500,m,color=teal);a.scatter(t+2500,v,color=navy,s=7,alpha=.65)
a.set(xlabel='JD − 2,450,000',ylabel='RV − 42.5 km/s  (m/s)',title='CORALIE A and joint orbital model')
a=ax[0,1]
for d,col,label in [(B,navy,'RV + isotropic orientation'),(A,teal,'RV + corrected Gaia'),(F,rust,'Joint, P fixed at 963 d')]:
 x=np.sort(d[:,10]);a.plot(x,np.arange(1,len(x)+1)/len(x),color=col,label=label)
a.axhline(.95,color='grey',ls=':',lw=1);a.set(xlim=(1,13),ylim=(0,1.04),xlabel='Companion mass (Jupiter masses)',ylabel='Cumulative probability',title='High masses are less likely with Gaia');a.legend(loc='lower right',fontsize=8,frameon=False)
a=ax[1,0];i=np.degrees(np.arccos(abs(A[:,8])))
a.hexbin(i,A[:,10],extent=(0,90,1,9),gridsize=52,cmap='GnBu',mincnt=1)
a.set(xlim=(0,90),ylim=(1,9),xlabel='Folded inclination (degrees)',ylabel='Mass (Jupiter masses)',title='Joint posterior with free period')
a=ax[1,1];tags=['base','q054','jerk','flatK','Gaia'];labs=['Empirical PSF','B/A = 0.054','Add jerk','Uniform K','Uncorrected']
for j,tag in enumerate(tags):
 x=get(1,tag)[:,10];lo,med,hi,top=np.percentile(x,[16,50,84,95]);c=teal if j<4 else rust
 a.plot([lo,top],[j,j],color=c,lw=1);a.plot([lo,hi],[j,j],color=c,lw=5);a.plot(med,j,'o',color=navy);a.text(top+.45,j,f'{top:.1f}',va='center',fontsize=9)
a.set(yticks=range(5),yticklabels=labs,ylim=(4.6,-.6),xlim=(0,19.5),xlabel='Mass (Jupiter masses)',title='Median, central 68% and 95th percentile')
fig.suptitle('HD 41004 Ab   /   CORALIE and Gaia DR4',fontsize=16,weight='bold')
fig.savefig('HD41004_joint.png',dpi=180)
