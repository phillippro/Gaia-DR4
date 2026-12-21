from screen import *
def compare(j):
 t=orig.loc[j].t0
 s=start(D.iloc[j//2],j%2)
 s.integrator='whfast';s.ri_whfast.safe_mode=0;s.ri_whfast.keep_unsynchronized=1;s.dt=.0625
 E=s.energy();drift=0
 for ti in range(100,int(t)+1,100):
  s.integrate(ti,exact_finish_time=0);s.synchronize();drift=max(drift,abs(s.energy()/E-1))
 b,c=s.orbits()[:2];q=c.a*(1-c.e)
 u=np.load('main/s%d.npy'%j)[-1];assert u[0]==s.t==t
 return [j,t,u[1],b.a,u[2],b.e,abs(b.e-u[2]),u[5],q,abs(q-u[5]),drift]
if __name__=='__main__':
 orig=pd.read_csv('main/screen.csv').set_index('j')
 with mp.Pool(2) as pool:
  v=pool.map(compare,list(orig[orig.trigger=='switch'].index))
 a=pd.DataFrame(v,columns='j t a a_half e e_half de qc qc_half dqc drift_half'.split())
 a.to_csv('fixed.csv',index=False)
 print(a[['de','dqc','drift_half']].describe())
