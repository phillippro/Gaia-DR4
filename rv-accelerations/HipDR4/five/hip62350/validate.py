"""Independent higher-density orbit mixtures and fresh held-out tests at selected schedules."""
from simulate import *
import simulate

def main():
 # Simulate with the same algorithm but a much denser latent-orbit bank.
 for k in names:
  a=sample('deep',k);b=orbit(a)
  v=np.empty((len(b),b.shape[1],len(times)),dtype=np.float32)
  for j in range(b.shape[1]):
   for i in range(0,len(b),400):
    v[i:i+400,j,:]=velocity(b[i:i+400,j:j+1],times-2017.5)
  np.save('cache/deep_'+k+'.npy',v)
  del v
 from power import main as power
 power()
 tasks=[]
 for n in [2,4,6,8,12,16,24,32,48,64,96]:
  for s in [1,3,5,10,20]:
   tasks.append(('deep','span',n,s,3.,0.,0.,512,12000,209))
  for scheme in ['spring','anchors','year1']:
   if n in [6,12,24,48]:
    tasks.append(('deep',scheme,n,3,3.,0.,0.,512,12000,209))
  if n in [6,12,24,48,96]:
   tasks.append(('deep','span',n,3,3.,4.,3.,512,12000,209))
   tasks.append(('deep','span',n,1,0.,0.,0.,512,12000,209))
 execute(tasks,'validation.csv',6)

if __name__=='__main__':main()
