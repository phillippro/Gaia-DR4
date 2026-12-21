import fitz,numpy as np,pandas as pd
for nam,page,idx,x0,dx,y0,dy,label in [('0812.2951.pdf',9,range(2295,2380,4),184.07,42.625,366.14,15.04,'M09'),('thesis.pdf',153,range(3,109,3),146.85,30,351.63,14.4,'D13')]:
 d=fitz.open(nam)[page].get_drawings()
 a=[]
 for i in idx:
  r=d[i]['rect'];assert r.width<.01
  a.append([2004+(r.x0-x0)/dx-(2 if label=='D13' else 0),(y0-(r.y0+r.y1)/2)/dy,r.height/(2*dy)])
 pd.DataFrame(a,columns=['year','OC_s','sigma_s']).to_csv(label+'.csv',index=False,float_format='%.5f')
 print(label,a[0],a[-1])
doc=fitz.open('thesis.pdf')
for pg,name,dy in [(145,'B',14.4),(148,'C2',9.6),(151,'D',28.8)]:
 d=doc[pg-1].get_drawings();a=[]
 for i in range(3,109,3):
  r=d[i]['rect'];assert r.width<.01
  a.append([2002+(r.x0-146.85)/30,(351.63-(r.y0+r.y1)/2)/dy,r.height/(2*dy)])
 pd.DataFrame(a,columns=['year','OC_s','sigma_s']).to_csv(name+'.csv',index=False,float_format='%.5f')
