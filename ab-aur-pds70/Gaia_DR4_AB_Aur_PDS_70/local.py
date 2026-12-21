exec(open('check.py').read().split('fig,axs')[0])
import csv
out=open('stats.csv','w');wr=csv.writer(out);wr.writerow('star east_mas north_mas filter sigma_mas value ring_median robust_score percentile'.split())
for name,u,w in [('AB_Aur',-17,-595),('PDS_70',96,-160),('PDS_70',-214,46)]:
 f=fits.getdata(name+'.fits')
 y,x=(np.indices(f.shape)-50.5)*30
 r=np.hypot(u,w);t=np.arange(360)*np.pi/180+np.arctan2(w,u)
 for s in [30,45,60]:
  a=gaussian_filter(f,s/30)
  for label,g in [('smooth',a),('local',a-gaussian_filter(f,2*s/30))]:
   z=map_coordinates(g,[50.5+r*np.sin(t)/30,50.5+r*np.cos(t)/30],order=1)
   c=z[2*r*abs(np.sin((t-t[0])/2))>120];med=np.median(c);score=(z[0]-med)/(1.4826*np.median(abs(c-med)))
   vals=[name,u,w,label,s,z[0],med,score,np.mean(c<z[0])*100];wr.writerow(vals);print(label,s,np.round(vals[5:],2))
   if name=='AB_Aur' and s==30:
    k=np.argmax(np.where(np.hypot(x-u,y-w)<120,g,-np.inf));print('peak',x.flat[k],y.flat[k],g.flat[k])
    print(np.round(g[25:36,45:56]).astype(int))
out.close()
