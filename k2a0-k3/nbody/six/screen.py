from stable import *
import glob
def survey():
 jobs=[]
 for k in modes:
  for j in range(4 if modes[k]>=5 else 3):
   s='chain%d_%d.npy'%(k,j)
   if not os.path.isfile(s):continue
   a=np.load(s)
   for i in range(5000 if k==3 else 3000,len(a),500):
    h={3:.8,22:.55,31:.14,23:.2,32:.18,33:.12}[k]
    job=(k,j,i,h,100)
    if not os.path.exists('runs/%d_%d_%d_%g_%d.txt'%job):jobs.append(job)
 if jobs:produce(jobs,3)
if __name__=='__main__':survey()
