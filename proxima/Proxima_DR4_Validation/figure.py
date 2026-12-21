from summarize import *
import matplotlib.pyplot as plt,pandas as pd
d=pd.read_csv('calibration.csv')
fig,ax=plt.subplots(2,2,figsize=(11.4,7.2),layout='constrained')
a,b,c,e=ax.flat
a.scatter(np.loadtxt('al.txt')[:,0],1000*d.res,s=13,color='#254466',label='Proxima residual')
a.scatter(np.loadtxt('al.txt')[:,0],1000*d.correction,s=10,color='#cc5520',label='Field correction')
a.set(xlabel='Days from J2017.5',ylabel='Along-scan position (µas)',title='A   |   Matched Gaia transits');a.legend(fontsize=8)
for pat,name,color in [('newcorr*.npz','Original','#627a99'),('testcorr*.npz','Field-corrected','#008779'),('testslow*.npz','Corrected + 100-day errors','#ba5020')]:
 ds=[load(f) for f in sorted(glob.glob(pat))];x=np.hstack([v[0] for v in ds]);w=np.hstack([v[1] for v in ds])/len(ds)
 print(pat,[quant(q,w).round(3) for q in x])
 i=x[1].argsort();b.plot(x[1,i],np.cumsum(w[i]),c=color,label=name,lw=2)
b.set(xlabel='Companion mass (Earth masses)',ylabel='Cumulative probability',xlim=(0,6),title='B   |   Conditional mass posterior');b.legend(fontsize=8)
for k,fn in enumerate(['inj_corr','inj_slow','block_corr']):
 f=np.load(fn+'.npz');cut=np.quantile(f['null'][:2000,0] if k<2 else f['emp'][:1000,0],.99)
 name=['Reference','100-day covariance','120-day block signs'][k];color=['#008779','#ba5020','#627a99'][k]
 y=[];z=[]
 for i in [35,70]:
  for m in [3,6,10]:
   r=f['i%dm%d'%(i,m)];ok=(r[:,0]>cut)&(abs(r[:,1]/1900-1)<.2);y.append(ok.mean()*100);z.append((ok&(abs(r[:,2]-i)<15)).mean()*100)
 print(fn,cut,y,z)
 for axis,q in [(c,y),(e,z)]:axis.bar(np.arange(6)+.25*(k-1),q,width=.24,color=color,label=name)
for axis,title in [(c,'C   |   Period recovered within 20%'),(e,'D   |   Period and inclination within tolerance')]:
 axis.set(xticks=np.arange(6),xticklabels=['3','6','10','3','6','10'],ylim=(0,116),ylabel='Recovery (%)',title=title,xlabel='Injected mass (Earth masses)')
 axis.axvline(2.5,color='lightgray');axis.text(1,105,'35°',ha='center');axis.text(4,105,'70°',ha='center')
for axis in ax.flat:axis.spines[['right','top']].set_visible(False)
fig.legend(*c.get_legend_handles_labels(),loc='outside lower center',ncol=3,frameon=False)
fig.savefig('Proxima_validation.png',dpi=180)
