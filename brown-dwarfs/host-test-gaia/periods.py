"""Check the previous 10 to 1000 day ambiguity including Gaia A."""
from search import *

def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))

def params(tag):
    return {r['host']:np.array(json.loads(r['parameters'])) for r in read('fixed.csv') if r['case']==tag}

def ranked(m,ref,h,p,number=8):
    U=np.linalg.qr(ref.jac)[0]
    scores=[]
    ang,D=poles(11)
    a,b=np.triu_indices(6)
    outer=(D[:,a]*D[:,b])*(1.+(a!=b))
    for j in range(0,len(p),90):
        X=residualize(U,np.stack([design(m,h,t,ref.x[15]) for t in p[j:j+90]]))
        if h=='B':
            Q=np.linalg.qr(X[:,:,:4])[0]
            scores.extend(np.sum((Q.transpose(0,2,1)@ref.fun)**2,axis=1))
        else:
            xt=X.transpose(0,2,1)
            num=-(xt@ref.fun)@D.T
            den=(xt@X)[:,a,b]@outer.T
            amp=np.clip(num/den,-1.,1.)
            scores.extend((amp*(2*num-den*amp)).max(1))
    scores=np.asarray(scores)
    peaks=find_peaks(np.r_[-np.inf,scores,-np.inf],distance=5)[0]-1
    idx=peaks[np.argsort(scores[peaks])[::-1][:number]]
    return scores,idx

def bound(p,T):
    return max(10.,1/(1/p+.75/T)),min(1000.,1/(1/p-.75/T))

def run():
    m=Joint()
    seeds0=params('gaia')
    n0=m.fit(seeds0['none'])
    b0=m.fit(seeds0['B'],'B')
    span=np.ptp(m.t)
    n=int(np.ceil(.099*span*6))+1
    p=1/np.linspace(.001,.1,n)
    output=[]
    rows=[]
    data=[p]
    for host,ref in [('B',n0),('A',n0),('AB',b0)]:
        scores,picks=ranked(m,ref,host[0],p,8)
        data.append(scores)
        print(host,'grid',p[picks].round(2),flush=True)
        guesses=[]
        for k in picks:
            t=p[k]
            q=seeds(m,ref,host[0],t)[0]
            if host=='AB':q=np.r_[q[:17],q[-4:],q[17:21]]
            guesses.append((t,q,'grid'))
        if host!='AB':
            with (DATA/'before_scan.csv').open() as f:
                prev=[r for r in csv.DictReader(f) if r['case']=='main' and r['host']==host]
            for r in prev:
                v=np.array(json.loads(r['params']))
                t=v[-1]
                # Include previous long-period alternatives whether or not they still rank highly.
                if t>450:guesses.append((t,seeds(m,ref,host,t)[0],'previous'))
        guesses.append((P0,seeds0[host],'published'))
        for t,q,origin in guesses:
            v=m.fit(q,host,t,bound(t,span))
            r=m.summary(v,host,'gaia',v.x[-1])
            r.update(start=t,origin=origin,gain=2*(ref.cost-v.cost))
            rows.append(r)
            print(host,origin,round(t,3),round(v.x[-1],4),round(r['score'],3),round(r[host[0]+'_mass_mj'],3),v.success,flush=True)
            write('period_refits.csv',rows)
        output.append(min([r for r in rows if r['host']==host and r['converged']],key=lambda r:r['score']))
    np.savetxt(OUT/'grid.csv',np.array(data).T,delimiter=',',header='period_d,B_gain,A_gain,A_gain_given_B_277d',comments='')
    write('best_periods.csv',output)
if __name__=='__main__':run()
