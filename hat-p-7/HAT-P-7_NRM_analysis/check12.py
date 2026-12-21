from extract import *
t=pd.read_csv('frames.csv')
for key in ['12_0366','12_0002','14_0002']:
 fs=t[t.key==key].file
 ft=np.mean([measure(*image(f)[:2])[2] for f in fs],0);ft/=ft[256,256]
 yx=np.array(np.where(maximum_filter(ft,11)==ft)).T-256
 yx=np.array(sorted(yx,key=lambda a:-ft[tuple(a+256)]))[:73]
 print(key, yx[:9].T,np.percentile(np.min(np.linalg.norm(yx[:,None,:]-tri.reshape(-1,2)[None,:,:],axis=-1),axis=0),[0,50,95,100]))
 h=fits.getheader('data/'+fs.iloc[0]);print([h.get(k) for k in ['CAMNAME','PMSNAME','FWONAME','ITIME','COADDS','ROTMode']])
