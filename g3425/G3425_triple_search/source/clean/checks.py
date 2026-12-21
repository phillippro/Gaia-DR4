from mc import *
import itertools
o=Search()
D=np.concatenate([templates(s,search_spin,'std') for s in (0,1)],axis=1)
ii=np.where(o.b[:,3]==0)[0]
kk=ii[np.argmax(o.values[ii])]
def outertest():
 model=D[:,o.x[kk],:].astype(float)
 amp=np.sum(Y*(o.W[bands]@model))/np.sum(model*(o.W[bands]@model))
 base=(o.W[bands]@(model@D.transpose(0,2,1))*amp).reshape(nseg,-1)
 sig=np.array(list(itertools.product([-1.,1.],repeat=13)),dtype='f')[:,np.arange(nseg)//3]
 ctrl=[]
 for sig1 in np.split(sig,32):
  sim=sig1@(o.B-base)+base.sum(axis=0)
  # search all configurations vs restricted projected inner velocity = 0
  full=o.search(sim)
  rest=(sim[:,o.I[ii]].sum(axis=-1)*o.Z[ii]).max(axis=1)
  ctrl.extend(np.c_[full,rest,full-rest])
 c=np.array(ctrl)
 print('best no inner',o.b[kk,:5],'scale',amp, 'observed',c[-1],'delta >= observed',np.sum(c[:,2]>=c[-1,2]-1.e-5),'of',len(c),'%,quantiles',np.quantile(c[:,2],[.5,.95,.99]),flush=True)
 pd.DataFrame(c,columns=['free','restricted','difference']).to_csv('outer_control.csv.gz',index=False)
def leave():
 raw=np.load('dots.npy')
 grams=np.stack([np.load('gram%d.npy'%l) for l in range(3)])
 out=[]
 for j in range(6):
  W=o.W.copy()
  for l in range(3):
   if W[l,j,j]>0:
    W[l]-=np.outer(W[l,:,j],W[l,j,:])/W[l,j,j]
  y=W[bands]@raw
  score=np.empty(len(o.b))
  for k in range(14):
   ix=np.where(o.x[:,0]//nv==k)[0];r=o.x[ix]
   g=np.zeros(len(ix))
   for l in range(3):
    for h in range(6):
     for t in range(6):
      g+=W[l,h,t]*grams[l,r[:,h],r[:,t]]
   A=np.sqrt(np.maximum(g,1.e-10))
   blk=sum(y[:,h,r[:,h]] for h in range(6))/np.maximum(A,.2*np.median(A))
   score[ix]=blk.sum(axis=0)/np.sqrt(np.mean(np.sum(blk*blk,axis=0)))
  b=np.argmax(score)
  print('drop',j,o.b[b,:5].round(3),score[b],flush=True)
  out.append([j,*o.b[b,:5],score[b],score[o.k]])
 pd.DataFrame(out,columns='drop scenario vsini period i phase score score_at_full_peak'.split()).to_csv('leave_epoch.csv',index=False)
outertest();leave()
