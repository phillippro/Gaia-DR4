"""Measure connected marker interiors from Figure 1. Numerical data only."""
import sys,csv,hashlib
from pathlib import Path
import numpy as np
from scipy.ndimage import label,find_objects
from PIL import Image
from collections import Counter
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=="d993b77d6efe782c275bcdb112b5122a96b852212b418bf75522a9dc41bd41c5"
v=np.array(Image.open(src))[:,:,:3]
pat=[]
for j in (0,2):
 mask=(v[:,:,j]>223)&(v[:,:,1]<22)&(v[:,:,2-j]<22)
 ll,num=label(mask,np.ones((3,3)))
 parts=find_objects(ll)
 r,c=parts[0];cy=r.start+(10 if j==2 else 13);cx=c.start+(11 if j==2 else 13)
 data=ll[r,c]==1
 dy,dx=np.where(data);dy+=r.start-cy;dx+=c.start-cx
 for i,(r,c) in enumerate(parts):
    x,y=c.start,r.start
    a,b=c.stop-x,r.stop-y
    qty=(ll[r,c]==i+1).sum()
    if qty<=2:continue
    u,w=np.where(ll[r,c]==i+1)
    xmin,xmax=c.stop-1-dx.max(),x-dx.min()
    ymin,ymax=r.stop-1-dy.max(),y-dy.min()
    valid=[]
    for cx in range(xmin,xmax+1):
        for cy in range(ymin,ymax+1):
            m=(ll[cy+dy,cx+dx]==i+1)
            if m.sum()!=qty:continue
            # exact interior, consistent with occlusion but no empty background
            qq=v[cy+dy,cx+dx]
            loss=(qq[:,1]>35).sum()+((~m)&(qq[:,j]>223)&(qq[:,1]<22)).sum()
            valid.append((loss,cx,cy))
    if not valid:
        print('missing',i,x,y,a,b,qty);continue
    valid.sort()
    cost,cx,cy=valid[0]
    if qty<len(dy) and (a<26 or b<25):
        print(j,x,y,a,b,qty,valid[:3],len(valid),sum(c[0]==cost for c in valid))
    pat.append([j,cx,cy,qty,round(10**((cx-1921)/1065.5),5),round(10**((1135-cy)/806),5)])
print(len(pat),Counter((j,('h' if r<0.1 else ('w' if r<1 else 'c'))) for j,x,y,n,r,m in pat))
assert len(pat)==189
with open(sys.argv[2],'w',newline='') as f:
 w=csv.writer(f);w.writerow(['kind','x','y','area','au','mass']);w.writerows(pat)
