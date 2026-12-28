from sample import *
import flexible as f,inspect
from deficit import T
# Keep both chains before marginal summaries.
source=inspect.getsource(f.work).split('    # Include CLS host')[0].replace('x=md.observations(name)','x=sim.observations(name,astrofactor=scale)')
def refit(item):
    name,scale=item
    ns=dict(vars(f),scale=scale,sim=sim)
    exec(source+'    return x,draws,ar,br\n',ns)
    x,y,ar,br=ns['work'](name)
    assert len(x.planets)==2
    M=x.M
    H=[];E=[];C=[];O=[];ok=np.ones(len(y),bool)
    for j in [0,1]:
        lp,h,k,phase,lk,c,o=y[:,j*7:j*7+7].T
        p=np.exp(lp);e=h*h+k*k
        ax=np.exp(lk)*p*np.sqrt((1-e**2)/(1-c*c))/(2*np.pi*sim.md.AU)
        m=0
        for _ in range(12):m=ax*((M+m)/p)**(2/3)
        a=((M+m)*p*p)**(1/3);m*=sim.md.mj
        ok&=(m>=.25)&(m<13)&(a>=1)&(a<12)
        H.append(m*np.sqrt(a));E.append(e);C.append(c);O.append(o)
    cos=C[0]*C[1]+np.sqrt((1-C[0]**2)*(1-C[1]**2))*np.cos(O[0]-O[1])
    tilt=np.rad2deg(np.arccos(np.clip(cos,-1,1)))
    D=amd(*H,*E,tilt);floor=amd(*H,*E)
    row=dict(name=name,scale=scale,keep=ok.mean(),accept=(ar+br)/2)
    for k,z in [('D',D),('floor',floor),('tilt',tilt)]:
        if not ok.any():continue
        for a,b in zip(['025','50','975'],np.quantile(z[ok],[.025,.5,.975])):row[k+a]=b
        if k!='tilt':row[k+'cold']=(z[ok]<=T).mean()
    for i,t in enumerate(np.array_split(D,2)):row['chain'+str(i)]=np.median(t)
    return row
if __name__=='__main__':
    init()
    names='108874 141399 95128 114783 128311 37124 24040'.split()
    with sim.get_context('fork').Pool(4) as pool:
        rows=pool.map(refit,[(n,s) for s in [1,2] for n in names])
    pd.DataFrame(rows).to_csv(out/'refits.csv',index=False)
