"""Diagnose the stellar-period modes of the direct broad searches."""
from draws import *
def main():
    out=[];bins=[]
    for j in [1,3,4]:
        for path,d in list_results('42581',j,['added']):
            with np.load(path) as z:
                x=z['x'];meta=z['meta'];w=probability(z['lw'])
            for k,t in enumerate(HOSTS[j]):
                if t!='A':continue
                a=orbit_values(x,meta,HOSTS[j],9,k)
                p=a['p']
                b=np.linspace(np.log(10.),np.log(1000.),2401)
                h,_=np.histogram(np.log(p),b,weights=w);ix=np.argsort(-h)
                u=dict(j=j,index=k,seed=d['seed'],logz=d['logz'])
                band=np.exp(.5*(b[1:]+b[:-1]))
                for r in ix[:8]:bins.append(dict(u,center=band[r],weight=h[r]))
                q=dict(u,mode=band[ix[0]],peak=h[ix[0]])
                for key,l,h in (('c',120,124),('long',560,600),('old',450,490),('intermediate',510,540)):
                    q[key]=w@((p>=l)&(p<=h))
                for key in ('p','K','m','e','alpha','i'):
                    for name,v in zip(('16','50','84'),quant(a[key],w,[.16,.5,.84])):q[key+name]=v
                out.append(q);print(j,k,d['seed'],np.round([q[m] for m in ('mode','peak','c','long','m50','K50','e50','alpha50')],4),flush=True)
    write('gl_stellar',out);write('gl_stellar_modes',bins)
if __name__=='__main__':main()
