from engine import *
# Independent, denser grid to test sensitivity of peak identification. Not used in detection or exclusion.
b=qmc.Sobol(3,scramble=True,seed=7761).random_base2(18)
b=np.c_[2*40**b[:,0],np.rad2deg(np.arccos(b[:,1])),b[:,2]]
W=weights(False)
full=[]
for s in (0,1):
 v=track(s,*b.T)
 ix=np.rint((v-velocity[0])/4).astype('i')
 ids=np.unique(ix,axis=0,return_index=True)[1]
 jx=ix[ids]
 for r in (0,10,25,35,50,75,100,150,200,250):
  D=templates(s,[r],'std')
  y=W[bands]@(Y@D.transpose(0,2,1))
  g=np.zeros(len(ids))
  for l in range(3):
   D1=D[bands==l].transpose(1,0,2).reshape(nv,-1);G=D1@D1.T
   for i in range(6):
    for j in range(6):g+=W[l,i,j]*G[jx[:,i],jx[:,j]]
  sc1=np.sqrt(np.maximum(1e-10,g))
  blk=sum(y[:,h,jx[:,h]] for h in range(6))/np.maximum(sc1,.2*np.median(sc1))
  score=blk.sum(axis=0)/np.sqrt(np.mean(np.sum(blk*blk,axis=0)))
  j=np.argmax(score);print(s,r,b[ids[j]].round(4),np.round(v[ids[j]],2),np.round(score[j],5),flush=True)
  hi=score.argsort()[::-1][:128]
  full.extend(np.c_[s*np.ones(len(hi)),r*np.ones(len(hi)),b[ids[hi]],v[ids[hi]],score[hi]])
pd.DataFrame(full,columns='scenario rotation P incl phase HI Jan Apr5 Apr6 Apr9 Dec stat'.split()).sort_values('stat',ascending=False).to_csv('fine_peaks.csv',index=False)
