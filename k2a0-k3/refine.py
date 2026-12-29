from search import *
import inspect
src=inspect.getsource(fit).replace('def fit(','def refined(')
src=src[:src.index(' H=(U')] + ''' power=np.empty((len(freqs),Y.shape[1]))
 for i in range(0,Y.shape[1],200):
  H=(U.transpose(0,2,1).reshape(-1,n)@Y[:,i:i+200]).reshape(len(freqs),4,-1)
  power[:,i:i+200]=np.sum(H**2,axis=1)/np.sum(Y[:,i:i+200]**2,axis=0)
''' + src[src.index(' k=power'):]
exec(src)
for sid in sys.argv[1:]:
 z=refined(glob.glob('fits/'+sid+'_*')[0],19999)
 pd.DataFrame([z]).to_csv(sid+'_refined.csv',index=False)
 print(sid,z['fap'],z['white_fap'],flush=True)
