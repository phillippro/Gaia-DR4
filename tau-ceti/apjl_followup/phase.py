"""Sensitivity of the velocity projection to unknown phase and period."""
from velocities import *
def main():
    data=out('velocities')
    rows=[]
    for r in out('orbits').itertuples():
        if r.HD not in set(data.HD):continue
        d=select(data,r.HD)
        h=2 if r.HD==128898 else 0
        tests=[('central',r.P,r.P,r.e,r.e,False)]
        if r.HIP in GIANTS or r.origin=='Kervella A.8' or r.label in ['Alpha Cir','Beta Hyi OA','HD 33564','HD 113337']:
            tests.append(('two_sigma',r.P-2*r.dP,r.P+2*r.dP,r.e,r.e,False))
        if r.HIP in GIANTS:
            tests.append(('central_slope',r.P,r.P,r.e,r.e,True))
            tests.append(('two_sigma_slope',r.P-2*r.dP,r.P+2*r.dP,r.e,r.e,True))
        for mode,lo,hi,e,f,tr in tests:
            w=search(d,r,lo,hi,e,f,tr,h)
            w.update(mode=mode,HD=r.HD)
            rows.append(w)
            print(r.label,mode,'min RMS, upper K, upper fraction',*[round(w[k],4) for k in ['min_rms','upper','upper_ratio']])
    save('phase_scan',rows)
def extended():
    data=out('velocities')
    rows=[]
    for r in out('orbits').itertuples():
        if r.HIP not in GIANTS:continue
        d=select(data,r.HD)
        for k,p,q,e,f in [('period',310,410,r.e,r.e),('eccentric',r.P-2*r.dP,r.P+2*r.dP,max(0,r.e-r.de),min(.9,r.e+r.de)),
                          ('broad',310,410,0,.9)]:
            w=search(d,r,p,q,e,f,False,0,fine=True)
            w.update(mode=k,HD=r.HD)
            rows.append(w)
            print(r.label,k,*[round(w[c],3) for c in ['min_rms','upper','upper_ratio']])
    save('extended_phase',rows)
if __name__=='__main__':
    main()
    extended()
