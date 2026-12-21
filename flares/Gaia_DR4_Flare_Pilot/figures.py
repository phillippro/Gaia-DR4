import pandas as pd,numpy as np
d=pd.read_csv('strict.csv');b=pd.read_csv('transits.csv');b=b[b.source_id==6078302347972286720]
def plot(name,xx,yy,xlim,ylim,xt,yt,xlab,ylab,labs,reg=False):
 x=lambda t:65+565*(t-xlim[0])/(xlim[1]-xlim[0]);y=lambda t:238-191*(t-ylim[0])/(ylim[1]-ylim[0])
 s='<svg width="100%" viewBox="0 0 660 285"><g font-family="Arial" font-size="13" fill="#18364e"><text x="10" y="20">'+ylab+'</text><text x="350" y="282" text-anchor="middle">'+xlab+'</text>'
 for t in yt:s+=f'<path d="M65 {y(t)}h565" stroke="#ccdade"/><text x="54" y="{y(t)+4}" text-anchor="end">{t}</text>'
 for t in xt:s+=f'<text x="{x(t)}" y="259" text-anchor="middle">{t}</text>'
 for i,(u,v,l,col) in enumerate(zip(xx,yy,labs,['#127c80','#df603e','#576583'])):
  s+=f'<circle cx="{195+155*i}" cy="15" r="5" fill="{col}"/><text x="{207+155*i}" y="20">{l}</text>'
  if not reg:s+='<polyline stroke="'+col+'" stroke-width="2.5" fill="none" points="'+' '.join(f'{x(t):.1f},{y(r):.1f}' for t,r in zip(u,v))+'"/>'
  else:
   for t,r in zip(u,v):s+=f'<circle cx="{x(t)}" cy="{y(r)}" r="4" fill="{col}"/>'
 if reg:
  a,c=np.polyfit(xx[1],yy[1],1);print(a,c);s+=f'<path d="M{x(-65)} {y(-65*a+c)}L{x(65)} {y(65*a+c)}" stroke="#df603e" stroke-width="1.3"/>'
 open(name+'.svg','w').write(s+'</g></svg>')
series=[np.sort(abs(z.Z5)) for z in [d[d.quiet],d[d.flare]]]
plot('ecdf',[z[z<=4] for z in series],[np.arange(1,sum(z<=4)+1)/len(z) for z in series],(0,4),(0,1),range(5),[0,.25,.5,.75,1],'|Z|   (5 parameters)','Cumulative fraction',['Quiet  n=1120','Flare  n=57'])
g=b[b.blend==1];u=np.deg2rad(g.theta);v=647.9814*np.sin(u)+479.3327*np.cos(u)
plot('blend',[v[~g.flare],v[g.flare]],[g.r5[~g.flare],g.r5[g.flare]],(-155,155),(-18,18),range(-150,151,50),[-15,-10,-5,0,5,10,15],'Projected separation (mas)','AL residual (mas)',['Other blended','Flare flags'],True)
