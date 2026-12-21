from mc import *
s=Search()
print('best amplitude/global error scale',s.obs,s.b[s.k,12:],s.obs*s.b[s.k,14]/s.b[s.k,12])
for scen in [0,1]:
 for rot in [0,25,50,100,150,200,250]:
  i=np.where((s.b[:,0]==scen)&(s.b[:,1]==rot))[0]; k=i[s.values[i].argmax()];c=s.contrib(k)
  print(scen,rot,'amp expected',round(s.b[k,12],3),'data relative',round(s.b[k,11]*s.b[k,14]/s.b[k,12],2),'block counts +',sum(c>0),'by range',np.round([np.sum(c[bands==l]) for l in range(3)],2),'epoch',np.round(s.raw.sum(axis=0)[np.arange(6),s.x[k]]*s.Z[k],2))
r=s.raw.sum(axis=0).reshape(6,2,-1,nv);print('per night best for each rotation (inc 0)')
print(velocity[r[:,1].argmax(axis=2)])
