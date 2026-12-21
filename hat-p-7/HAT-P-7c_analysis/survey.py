import pandas as pd,numpy as np,glob,os
from astropy.io import fits
from scipy.ndimage import gaussian_filter,median_filter,maximum_filter
d=pd.read_csv('koa.csv')
rows=[]
for f in sorted(glob.glob('data/*')):
 im,h=fits.getdata(f,header=True)
 s=gaussian_filter(im.astype(float),1.5)
 y,x=np.unravel_index(s.argmax(),s.shape)
 b=np.median(im[::6,::6])
 w=im[max(y-5,0):y+6,max(x-5,0):x+6]
 rows.append([os.path.basename(f),h['FILTER'].split()[0],h['DATE-OBS'],h['ROTMODE'],h['ROTPOSN'],h['PARANG'],h['ITIME'],h['COADDS'],im.shape[0],x,y,b,w.max()/h['COADDS'],s[y,x],h.get('SHRNAME')])
z=pd.DataFrame(rows,columns='file band date mode rot par it n side x y bg pk sm shutter'.split());z.to_csv('survey.csv',index=False)
print(z.groupby(['date','band','it'])[['pk','side','sm','x','y']].median().round(1))
