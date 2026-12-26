"""Detailed circular scan after the local tau Ceti extrema reached search edges.
This is a sensitivity analysis. A gain in the fitted data is not a detection.
"""
from joint import *
from scipy.optimize import minimize_scalar
from time import monotonic

def scan(r,m,k,variant='base'):
    blocks=prepare(r,m,k,variant)
    per=np.unique(np.round(np.r_[np.arange(310.,410.01,.5),Y,r.P,r.P-2*r.dP,r.P+2*r.dP],8))
    y=np.concatenate([a.u for a in blocks])
    ref=ephemeris(r)
    def point(P):
        p=np.array([P,0.,0.])
        B,_=stack(blocks,p)
        q,opt=best_fixed(B,y,r)
        score=full_gain(B,y,q)
        info=angles(q,P,0.,r.plx)
        record=dict(P=P,gain=score,**info,**opt)
        off=0
        for a in blocks:
            sub=B[off:off+a.count]
            off+=a.count
            u=np.linalg.lstsq(sub,a.u,rcond=None)[0]
            record[a.key+'_free']=full_gain(sub,a.u,u)
            record[a.key+'_part']=full_gain(sub,a.u,q)
        np.testing.assert_allclose(sum(record[a.key+'_part'] for a in blocks),score,atol=1.e-5)
        return record
    meta=dict(method=ast.st.METHODS[m],model=k,variant=variant)
    tab=pd.DataFrame([point(float(P)) for P in per]).assign(**meta)
    maxima=[]
    for name,(l,h) in [('year',(310.,410.)),('nominal',(r.P-2*r.dP,r.P+2*r.dP))]:
        sub=tab[tab.P.between(l-1.e-7,h+1.e-7)]
        best=sub.loc[sub.gain.idxmax()]
        a=max(l,best.P-.55)
        b=min(h,best.P+.55)
        search=minimize_scalar(lambda x:-point(x)['gain'],bounds=(a,b),method='bounded',options=dict(xatol=1.e-5))
        v=point(search.x) if -search.fun>best.gain else point(best.P)
        maxima.append(dict(**meta,window=name,grid=best.P,**v))
    return tab,maxima
def run():
    t=monotonic()
    r=labels()['Tau Ceti']
    allrows=[];peaks=[]
    for m,k,variant in [(0,'visits','base'),(0,'raw','base'),(1,'visits','base'),(1,'raw','base'),
                         (0,'raw','offset'),(0,'visits','cluster'),(0,'visits','hip1')]:
        a,b=scan(r,m,k,variant)
        allrows.append(a)
        peaks.extend(b)
        print(round(monotonic()-t),m,k,variant,[(round(z['P'],3),round(z['gain'],2),round(z['K'],2)) for z in b])
        pd.DataFrame(peaks).to_csv(TMP/'tau_peaks.tsv',sep='\t',index=False)
    save('tau_profile',pd.concat(allrows,ignore_index=True),15)
    save('tau_peaks',peaks,15)
if __name__=='__main__':run()
