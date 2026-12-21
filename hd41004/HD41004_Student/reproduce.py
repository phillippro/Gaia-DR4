import os
os.chdir('HD41004')
exec(open('fit.py').read())
os.chdir('..')
import matplotlib.pyplot as plt
navy='#163451'; teal='#007971'; red='#c14d25'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aabbcc','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
f,ax=plt.subplots(figsize=(7.2,2.25),layout='constrained')
ax.plot(periods,rss,color=navy,lw=1.7)
ax.axhline(profile(963)[0],color=red,ls='--',lw=.9)
for P,col,offset in [(963,red,(-95,22)),(1055,teal,(26,13))]:
 v=profile(P)[0];ax.scatter(P,v,color=col,zorder=4);ax.annotate(f'{P:,} d',(P,v),xytext=offset,textcoords='offset points',arrowprops=dict(arrowstyle='-',color=col),color=col,weight='bold')
ax.set(xlabel='Trial period (days)',ylabel='Residual RMS (mas)',xlim=(400,1600),ylim=(.28,max(rss)+.008))
f.savefig('profile.png',dpi=210)
f,axs=plt.subplots(1,2,figsize=(7.2,2.22),layout='constrained',sharey=True)
for a,U,title,col in zip(axs,[X,A],['Six-parameter fit','With acceleration and scan terms'],[navy,teal]):
 r=y-U@np.linalg.lstsq(U,y,rcond=None)[0];a.axhline(0,color='#aabbcc',lw=.75);a.scatter(t+2017.5,r,s=18,color=col,alpha=.78);a.set(title=title,xlabel='Epoch (TCB year)',xticks=[2015,2017,2019])
axs[0].set_ylabel('Along-scan residual (mas)')
f.savefig('scatter.png',dpi=210)
R=list(csv.DictReader(open('HD41004/epoch_parameters_rvs_single.csv')))
print('RVS rows',len(R),'valid',sum(r['rv_validity_flag']=='true' for r in R))
for k in ['radial_velocity','radial_velocity_error']:
 w=np.array([float(r[k]) for r in R if r['rv_validity_flag']=='true'])
 print(k,np.percentile(w,[0,50,100]),np.std(w))
np.savetxt('period_scan.csv',np.c_[periods,rss],delimiter=',',header='period_days,rms_mas',comments='')
