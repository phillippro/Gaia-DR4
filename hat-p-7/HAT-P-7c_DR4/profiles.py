import model as m,numpy as np,sys
mode=sys.argv[1];m.setup(mode=='quad',.03 if mode=='floor' else 0,True)
a=np.loadtxt('fits');a=a[a[:,0].argsort()]
starts=[a[0,1:]]
for x in a:
 if all(abs(q[1]-x[2])>.26 or abs(q[5]-x[6])>.4 or abs(q[2]-x[3])>.3 for q in starts):starts.append(x[1:])
 if len(starts)>=6:break
if mode=='quad': starts.extend(a[::8,1:])
f=sorted([m.opt(q) for q in starts],key=lambda x:x[0])
print(-1,0,*f[0],flush=True)
for i,grid in [(1,[10,13,18,25,30,40,50,60,70,80,90,100,120,150,200,300,490]),(5,[10,20,30,40,50,60,70,80,90,100,110,120,130,140,150,160,170]),(0,[12,15,18,20,22,25,28,32,40,60,100,200,450])]:
 for sign in [-1,1]:
  last=f[0][1:]
  for v in sorted(grid,reverse=sign<0):
   z=np.cos(np.radians(v)) if i==5 else np.log(v)
   if ((z-f[0][i+1])*(-1 if i==5 else 1))*sign<0:continue
   best=min([m.opt(q,i,z) for q in [last]+[r[1:] for r in f[:4]]+[a[-1,1:]]],key=lambda x:x[0])
   print(i,v,*best,flush=True);last=best[1:]
