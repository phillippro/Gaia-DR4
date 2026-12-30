"""H-band flux and photocentre scales for an unresolved companion to B.

Use ATMO 2020 tracks on the same MKO system as Wahhaj et al. Table 1.
This is an illustrative two-body light fraction, not an RV estimator or a
limit from a high-resolution spectroscopic contrast measurement.
"""
import sys,hashlib,tarfile
from pathlib import Path
import csv
import numpy as np
D=Path(__file__).resolve().parent
ages=np.array([.05,.10,.15,.20])
# M_H for the unresolved subsystem, with distance as in the source.
MH=11.14
def save(p,a):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for v in a for k in v)));w.writeheader();w.writerows(a)
def tracks(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='16f78736bf85b0c4c8c5354fec17c1342764b3f4fb6474a5c5e7289b26408285'
    d=[]
    with tarfile.open(path,'r|gz') as tar:
        for a in tar:
            if not a.name.startswith('evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/') or not a.name.endswith('.txt'):continue
            x=np.loadtxt(tar.extractfile(a).read().splitlines(),usecols=[0,1,2,3,8])
            m=x[0,0]*1047.35
            if m>21:continue
            assert np.ptp(x[:,0])<1.e-8 and (np.diff(x[:,1])>0).all()
            for age in ages:
                j=np.searchsorted(x[:,1],age)
                if not 0<j<len(x):continue
                sub=x[j-1:j+1]
                if np.min(sub[:,-1])<1.:continue
                y=[np.interp(np.log(age),np.log(sub[:,1]),q) for q in sub[:,2:].T]
                d.append(dict(age=age,mass=m,Teff=y[0],logL=y[1],MH=y[2],file=a.name))
    d.sort(key=lambda r:(r['age'],r['mass']))
    save(D/'secondary_MKO.csv',d)
def main():
    rows=list(csv.DictReader(open(D/'secondary_MKO.csv')));s=[]
    # Masses always refer to the interior pair. Use 31 MJup for total.
    for age in ages:
        t=[v for v in rows if float(v['age'])==age]
        m=np.array([float(r['mass']) for r in t])
        assert np.min(np.diff(m))>0
        print(age,m.min(),m.max())
        for q in [.743,1.,1.5,2.,2.622,3.,5.,7.,10.,13.]:
            if q<m.min() or q>m.max():continue
            j=np.searchsorted(m,q)
            if m[j]/m[j-1]>2.1:continue
            teff,mh,lum=[np.interp(np.log(q),np.log(m),[float(r[k]) for r in t]) for k in ('Teff','MH','logL')]
            beta=10.**(-.4*(mh-MH))
            # The first moment of two copies of the same spectrum changes
            # by beta * relative speed. Do not equate this with a CCF shift.
            P=169.4;a=((31./1047.35)*(P/365.25)**2)**(1./3)
            k=2*np.pi*a*149597870700./(P*86400.)
            gamma=q/31.
            s.append(dict(age=age,mass=q,Teff=teff,logL=lum,H=mh,primary_system_H=MH,
                  flux_fraction=beta,mass_fraction=gamma,photocentre_to_dark=1.-beta/gamma,
                  circ_k_rel=k,centroid_shift=beta*k,extreme_e08=beta*k*3.,
                  min_fraction_for_100ms=100./k,lo=m[j-1],hi=m[j]))
    save(D.parent/'results/cd_moon_light.csv',s)
if __name__=='__main__':
    if len(sys.argv)>1:tracks(Path(sys.argv[1]))
    main()
