from spec import *
for arm in [3,1]:
 flux=[]
 for j,f in enumerate(files):
  img=get(f,arm)
  tr=trace(img,arm) if j<3 else tr
  if arm==3 and j==0:tr=trace(get(files[1],arm),arm)-12.8
  sp=strip(img,tr)
  if arm==1:sp=sp[:34][::-1]
  print(j,arm,len(sp),np.median(np.std(norm(sp),axis=1)),flush=True)
  flux.append(sp)
 np.save('arm%d'%arm,np.array(flux))
np.savetxt('dates',np.array([bary(f) for f in files]))
