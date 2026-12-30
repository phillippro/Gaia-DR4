"""Inspect residuals from one common orbit. Keep original visit IDs."""
from check import *
def diagnostics(c,h,z):
    val,p,d=h.get(z)
    beta=d[10:21]
    out=[]
    visits=read(P/'gaia'/'visits.csv')
    for j,a in enumerate(h.data[:h.ng]):
        t,u,v,y,s,pf,color,b,sc=a
        x,w=orbit(np.array([t]),p[0]*Y,p[1],p[2])[0].ravel()
        rot=np.array([u*x,u*w,v*x,v*w])
        b=int(b)
        v0=np.r_[u,v,u*sc*t/Y,v*sc*t/Y,color*(1-b),color*b,pf*sc]@beta[:7]
        v1=sc*(b-p[3]/(1.+p[3]))*(rot@beta[7:])
        r=next(r for r in visits if r['body']=='AB'[b] and r['mode']==('standard' if c=='base' else c) and abs(float(r['t'])-t)<1.e-5)
        out.append(dict(r,err=s,model=v0+v1,delta=y-v0-v1,sep=(rot@beta[7:])*sc))
    return out
if __name__=='__main__':
    out=[]
    for c in ['base','median','strict']:
        h=Likelihood(c)
        z=start(h);z[:6],d=location(c);data=diagnostics(c,h,z)
        for b in 'AB':
            a=[r for r in data if r['body']==b]
            for r in sorted(a,key=lambda r:-abs(float(r['delta'])))[:4]:
                print(b,r['transit_id'],*np.round(qrow(r,'t','delta','sep','g_mag','sigma','scaled','chi','multi','blended'),2))
        out.extend(data)
    write(P/'outliers.csv',out)
