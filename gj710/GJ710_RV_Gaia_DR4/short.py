exec(open('fit.py').read().split('periods=')[0].replace('1001','301').replace('+.001','+1/300').replace('np.arange(128)*2*np.pi/128','np.arange(64)*2*np.pi/64'))
from concurrent.futures import ProcessPoolExecutor
null=rv(0,True)[0]
def check(P):
 val,q,cov,h=rv(P,True)
 q=q[-2:];cov=cov[-2:,-2:]
 lr=joint(P,q,cov)[0]
 return P,np.linalg.norm(q),null-val-2*np.log(len(V)),lr,null-val-2*np.log(len(V))+2*lr
with ProcessPoolExecutor(5) as pool:
 rows=np.array(list(pool.map(check,np.arange(30,41,.05))))
np.savetxt('short.csv',rows,header='P_d,K,RV_deltaBIC,log_Gaia_ratio,combined_diagnostic',delimiter=',',comments='')
