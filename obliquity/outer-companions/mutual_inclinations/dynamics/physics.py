"""A leading-order present-day coupling diagnostic following Lai, Anderson & Pu (2018)."""
from pathlib import Path
import sys,csv,html,re
import numpy as np
HERE=Path(__file__).resolve().parent
RESULT=HERE.parent/'results'
PARENT=HERE.parent.parent
EPOCH=PARENT/'epoch_study'/'results'
sys.path.insert(0,str(HERE.parent))
from ranks import test,lorho,summarize,Z84
from common import read,by,wrap,half
JUP=0.000954588
RSUN=695700./149597870.7
RGM=1.3271244e11/299792.458**2/149597870.7
DAY=86400.
V0=2*np.pi*695700./DAY
def save(file,rows):
    rows=list(rows)
    with (HERE/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader()
        for a in rows:
            w.writerow({k:('' if isinstance(v,(float,np.floating)) and np.isnan(v) else v)for k,v in a.items()})
def num(x):
    return float(x) if x else np.nan
def ref(r,k):
    return html.unescape(re.sub('<.*?>','',r[k+'_reflink'])).strip()
def central(r,k):
    return num(r[k]) if r[k+'lim']=='0' and num(r[k])>0 else np.nan
def star(t):
    return [num(t[k])for k in ['st_mass','st_rad','pl_bmassj','pl_orbper']]
def pmax(t):
    return V0*float(t['st_rad'])/central(t,'st_vsin')
def spin(t):
    return central(t,'st_rotp')
def core(s,m2,P2,e2,k=.06,kq=.01):
    """All periods in days, masses M_sun (star) and M_Jup (planets), stellar radius R_sun.
    Characteristic precession frequencies divided by 2 pi. Inner orbit circular.
    Include outer mass in conversion P_2 to a_2. Neglect inner mass in M_star.
    """
    M,R,m,P=s
    m=m*JUP;R=R*RSUN;mp=m2*JUP
    a=(M*(P/365.25)**2)**(1./3.)
    b=((M+mp)*(P2/365.25)**2)**(1./3.)*np.sqrt(1.-e2**2)
    B=1.5*kq/k*m/M*(R/a)**3
    C=1.5*kq/k*mp/M*(R/b)**3
    g=.75*mp/M*(a/b)**3/P
    q=k*M/m*(R/a)**2*P
    pc=(B+C+np.sqrt((B+C)**2+4*g*B*q))/(2*g)
    gr=3*RGM*M/a/P/g
    return g,B,C,q,pc,gr
def eps(t,prot):
    g,B,C,q=t[:4]
    return (g*prot-C)/(B*(1+q/prot))
def attributes(t):
    limit=pmax(t); per=spin(t)
    return dict(Msun=float(t['st_mass']),Rsun=float(t['st_rad']),mass_inner_mj=float(t['pl_bmassj']),
                Pinner_day=float(t['pl_orbper']),ecc_inner=num(t['pl_orbeccen']),ecc_inner_limit=t['pl_orbeccenlim'],
                vsini_kms=central(t,'st_vsin'),vsini_ref=ref(t,'st_vsin'),Pmax_day=limit,
                Prot_day=per,Prot_ref=ref(t,'st_rotp'),
                Prot_over_Pmax=per/limit)
def readstars():
    T=by(HERE/'stellar.csv','pl_name')
    S=by(EPOCH/'sample.csv'); selection=by(EPOCH/'selection.csv')
    assert len(T)==374
    for h,r in S.items():
        t=T[r['planet']]
        assert t['hostname']==h and r['source_id']==selection[h]['source_id']
        assert np.allclose(star(t),[float(r[k])for k in ['star_msun','star_rsun','mass_in_mj','period_d']],equal_nan=True)
    return T,S,selection
