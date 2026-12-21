import pandas as pd,numpy as np
from scipy.stats import beta
d=pd.read_csv('period_trials.csv.gz')
t=pd.read_csv('rate_0_std_3.csv').threshold.iloc[0];obs=pd.read_csv('peaks0.csv').stat.iloc[0]
d['detected']=d.score>t;d['weak']=d.score<=obs+.00001
d['correct']=d.detected&(abs(d.P_fit/d.P-1)<=.05)
d['closeRV']=d.detected&(d.rms_v<=10)
def table(keys,name):
 a=d.groupby(['scenario','vsini']+keys,observed=True).agg(N=('score','size'),detect=('detected','mean'),weak=('weak','mean'),correct=('correct','mean'),within10=('closeRV','mean')).reset_index()
 k=np.rint(a.weak*a.N)
 a['upper95']=np.where(k==a.N,1.,beta.ppf(.95,k+1,a.N-k))
 a.to_csv('group_'+name+'.csv',index=False)
 return a
for key,col,bins in [('period','P',[2,5,10,20,40,80]),('inclination','i',[0,30,60,90]),('phi','phase',[0,.25,.5,.75,1])]:
 d[key]=pd.cut(d[col],bins,right=False);e=table([key],key)
 print(e[(e.scenario==1)&(e.vsini==35)].round(4).to_string(index=False))
a=table([],'all');print(a.round(4).to_string(index=False))
c=table(['period','inclination'],'pi')
print(c[(c.scenario==1)&(c.vsini==35)].round(4).to_string(index=False))
table(['period','inclination','phi'],'piphi')
