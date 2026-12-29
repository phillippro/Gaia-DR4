from direct import *
import matplotlib.pyplot as plt
rng=np.random.default_rng(56)
allrows=[]
def get(k,x):
 q,B,C,g,gs,h,hs,l1,l2,l3=evaluate(x,True)
 # Draw remaining coefficients given parallax, then draw both RV offsets.
 eps=np.einsum('bij,bj->bi',np.linalg.cholesky(C),rng.normal(size=B.shape))
 B+=eps-C[:,:,2]*(eps[:,2]/C[:,2,2])[:,None]
 gg=g+gs*rng.normal(size=len(g));ga=h+hs*rng.normal(size=len(h))
 tmp=mod.T;mod.T=np.r_[tmp,D.t.values]
 wide=orbit(q[:,:7]);short=orbit(q[:,7:14])
 third=orbit(q[:,16:23]) if k else 0*short
 mod.T=tmp
 scale=(28.70274/B[:,2])[:,None]
 ast=(wide+short+third)[:,:n]+B@X.T
 rv=(wide+short+third)[:,n:]*scale+np.c_[np.tile(gg[:,None],(1,len(u))),np.tile(ga[:,None],(1,len(D)))]
 Y=np.r_[v,D.rv.values]
 out=dict(plx_mas=B[:,2],pmra=B[:,3],pmdec=B[:,4],AL_jitter_mas=np.exp(q[:,14]),Gaia_jitter_kms=np.exp(q[:,15]),APO_jitter_kms=np.exp(x[:,-1]),Gaia_gamma=gg,APO_gamma=ga,L_AL=l1,L_GaiaRV=l2,L_APO=l3)
 M=rng.normal(.804,.015,len(x))
 out['Mstar']=M.copy()
 for j in ([7,0] if not k else [16,7,0] if k==12 else [7,16,0]):
  P,e,Tp,A,i,w,O=q[:,j:j+7].T
  i0=i<0;w=w+i0*np.pi;O=O+i0*np.pi
  f=A/B[:,2]/(P/365.25)**(2/3)
  mass=f*M**(2/3)
  for _ in range(15):mass=f*(M+mass)**(2/3)
  M+=mass
  for name,val in dict(P=P,e=e,Tp=Tp,alpha_mas=A,i_deg=np.degrees(abs(i)),omega_deg=np.degrees(w)%360,node_deg=np.degrees(O)%360,K_kms=tw*1731.45684*A/B[:,2]/P*abs(np.sin(i))/np.sqrt(1-e**2),dark_MJ=mass*1047.35).items():
   out[{7:'short',0:'wide',16:'third'}[j]+'_'+name]=val
 return pd.DataFrame(out),np.c_[ast,rv],np.c_[third[:,:n],third[:,n:]*scale]
for k in [0,12,41]:
 init(k);z=np.load('long%d.npz'%k)
 x=z['x'][300::12].reshape(-1,z['x'].shape[-1])
 chunks=[get(k,c) for c in np.array_split(x,16)]
 df=pd.concat([c[0] for c in chunks],ignore_index=True)
 df.insert(0,'walker',np.tile(np.arange(96),100));df.insert(0,'step',np.repeat(np.arange(300,1500,12),96))
 df.to_csv('draws%d.csv.gz'%k,index=False)
 stats=df.iloc[:,2:].quantile([.025,.16,.5,.84,.975]).T;stats.insert(0,'window',k);allrows.append(stats)
 pred=np.vstack([c[1] for c in chunks]);sig=np.vstack([c[2] for c in chunks])
 obs=np.r_[y,v,D.rv.values];err=np.r_[s,sv,D.err.values];tm=np.r_[T,D.t.values]
 L,med,H=np.percentile(pred,[16,50,84],0)
 seg=[slice(0,n),slice(n,n+len(u)),slice(n+len(u),None)]
 print(k,'RMS',*[np.sqrt(np.mean((obs[j]-med[j])**2)) for j in seg])
 pd.DataFrame(dict(instrument=['AL']*n+['GaiaRV']*len(u)+['APOGEE']*4,t=tm,obs=obs,formal_sigma=err,q16=L,q50=med,q84=H,residual=obs-med)).to_csv('pred%d.csv'%k,index=False)
 if k!=41:continue
 fig,axs=plt.subplots(3,1,figsize=(9,8),layout='constrained')
 for j,(ax,sl,name) in enumerate(zip(axs,seg,['Gaia AL (mas)','Gaia RV (km/s)','APOGEE RV (km/s)'])):
  baseline=np.median((pred-sig)[:,sl],0);r=obs[sl]-baseline
  ax.errorbar(tm[sl],r,yerr=err[sl],fmt='.',color='#57677f',alpha=.8,label='Data after subtracting other terms')
  a,b,c=np.percentile(sig[:,sl],[16,50,84],0)
  ax.vlines(tm[sl],a,c,color='#c2471b',lw=2);ax.scatter(tm[sl],b,s=9,color='#c2471b',label='Third orbit, median and 68% interval')
  ax.axhline(0,ls=':',color='silver');ax.set_ylabel(name);ax.spines[['top','right']].set_visible(False)
  if not j:ax.legend(loc='upper center',bbox_to_anchor=(.5,1.22),ncol=2,frameon=False,fontsize=9)
 axs[-1].set_xlabel('Days from J2017.5 (TCB)');fig.suptitle('Gaia 1310908754150989824   /   41-day mode   /   formal error bars',fontsize=13)
 fig.savefig('joint.png',dpi=145)
pd.concat(allrows).to_csv('joint_parameters.csv',index_label='parameter')
