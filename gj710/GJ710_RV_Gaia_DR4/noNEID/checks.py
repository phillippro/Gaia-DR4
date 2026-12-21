exec(open('fit.py').read().split('periods=')[0].replace('1001','301').replace('+.001','+1/300').replace('np.arange(128)*2*np.pi/128','np.arange(64)*2*np.pi/64'))
from concurrent.futures import ProcessPoolExecutor
null=rv(0,True)[0]
def check(P):
 val,q,cov,h=rv(P,True)
 q=q[-2:];cov=cov[-2:,-2:]
 lr=joint(P,q,cov)[0]
 return P,np.linalg.norm(q),null-val-2*np.log(len(V)),lr,null-val-2*np.log(len(V))+2*lr
with ProcessPoolExecutor(5) as pool:
 rows=np.array(list(pool.map(check,[*np.arange(550,755,5),*np.arange(118,128.1,.25),*np.arange(175,241)])))
np.savetxt('scan.csv',rows,header='P_d,K,RV_deltaBIC,log_Gaia_ratio,combined_diagnostic',delimiter=',',comments='')
for sub in [rows[:41],rows[41:82],rows[82:]]:
 print(sub[sub[:,2].argmax()],sub[sub[:,4].argmax()])
print(rows[16:25])
for label,base in [('Halpha',np.c_[B,(H>.07)*1.,(H-.053)*(H>0)*(H<.07)*1000]),('noTrend',G),('2019offset',np.c_[B,(J==0)*(T<300)*1.])]:
 n0=rv(0,True,base)[0]
 for P in [36.8,123,191,202,650]:
  val,q,cov,h=rv(P,True,base)
  print(label,P,round(np.linalg.norm(q[-2:]),2),round(n0-val-2*np.log(len(V)),2),round(joint(P,q[-2:],cov[-2:,-2:])[0],2))
