"""Conditional temperature and Ks checks for the high-sensitivity G 210-26 B.

Read two published grids. Compare MKs only on its native 2MASS system.
No extrapolation, age/metallicity inference or classification from colour.
The ATMO input is an unmodified public tarball read without extraction.
"""
import csv,sys,tarfile
from pathlib import Path
import numpy as np
from math import log10
DATA=Path(__file__).resolve().parent/'data'
RESULT=DATA.parents[1]/'results'
ages=np.array([.05,.10,.20,.30,.40,.50,.80,1.,2.,3.,5.,8.,10.])
J=1047.35
def write(f,items):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in items for k in r)))
        w.writeheader();w.writerows(items)
def read(f):
    with open(DATA/f) as h:return list(csv.DictReader(h))
def atmo(p):
    t=[]
    with tarfile.open(p,'r|gz') as ar:
        for obj in ar:
            if not obj.name.startswith('evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/') or not obj.name.endswith('.txt'):continue
            a=np.loadtxt(ar.extractfile(obj).read().splitlines(),usecols=(0,1,2))
            assert np.ptp(a[:,0])<1.e-8
            assert (np.diff(a[:,1])>0).all()
            for age in ages:
                if not a[0,1]<=age<=a[-1,1]:continue
                v=np.interp(np.log(age),np.log(a[:,1]),a[:,2])
                t.append(dict(Msun=a[0,0],age=age,Teff=v))
    assert len(t)>500
    t.sort(key=lambda r:(r['age'],r['Msun']))
    write(DATA/'atmo_T.csv',t)
def grids():
    b=[]
    for ln in (DATA/'BHAC15_iso.2mass').read_text().splitlines():
        if 't (Gyr)' in ln:age=float(ln.split('=')[1])
        if not ln.strip().startswith('0.'):continue
        x=list(map(float,ln.split()))
        if x[0]>.16 or age not in ages:continue
        b.append([age,x[0],x[1],x[8]])
    a=[[float(r[k]) for k in ('age','Msun','Teff')]+[np.nan] for r in read('atmo_T.csv')]
    return dict(BHAC15=np.array(b),ATMO2020=np.array(a))
def invert(t,x,k):
    # Enumerate all neighbouring crossings. Do not extend an end point.
    test=t[:,k]-x;ix=np.where(test[:-1]*test[1:]<=0.)[0]
    q=[]
    for i in ix:
        if test[i]==test[i+1]:continue
        f=-test[i]/(test[i+1]-test[i]);r=t[i]*(1.-f)+f*t[i+1]
        if not q or abs(r[1]-q[-1][1])>1.e-8:q.append(r)
    return q
def go():
    r=next(r for r in read('../targets.csv') if r['key']=='g210')
    def row(fn,j='B'):return next(s for s in read(fn+'.csv') if s['source_id']==r[j.lower()+'_id'])
    T=row('paired_xp');P=row('gaia','A');I=row('paired_ir')
    assert I['ph_qual']=='AAA' and I['number_of_mates']=='0' and float(I['angular_distance'])<.10
    pi=float(P['parallax']);ks=float(I['ks_m'])
    M=ks+5.*log10(pi/100.)
    t=float(T['teff_espucd']);s=float(T['teff_espucd_uncertainty'])
    rows=[]
    for name,g in grids().items():
        for age in ages:
            z=g[g[:,0]==age]
            assert len(z)>=2 and np.all(np.diff(z[:,1])>0.)
            d=dict(key='g210',grid=name,age=age,T=t,sT=s,plx=pi,ks=ks,MKs=M,highest_M=J*z[-1,1],
                   highest_T=z[:,2].max())
            for test,x,k in [('Teff',t,2),('T_minus',t-s,2),('T_plus',t+s,2),('Ks',M,3),('Ks_pair',M+2.5*log10(2.),3)]:
                if k==3 and name=='ATMO2020':continue
                u=invert(z,x,k);d['n_'+test]=len(u)
                if len(u)!=1:continue
                v=u[0]
                d['mass_'+test]=v[1]*J
                if test=='Teff' and name=='BHAC15':
                    d.update(MKs_T=v[3],diff_MKs=v[3]-M)
                if k==3:d['T_'+test]=v[2]
            rows.append(d)
    write(RESULT/'g210_scales.csv',rows)
    print(len(rows),T['flags_espucd'],pi,ks,M)
if __name__=='__main__':
    if len(sys.argv)>1:atmo(sys.argv[1])
    go()

