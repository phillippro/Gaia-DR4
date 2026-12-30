"""CD−35 2722. Are two independent Keplerians a good dynamical approximation?

Finite horizon, point-mass perturbations between the two putative satellites
and B. The Jacobi elements reproduce both radial-velocity amplitudes and
phases in the non-interacting limit. This is a stress test of kinematic
samples. No survival cut is applied to a marginal likelihood.
"""
from pathlib import Path
import csv,sys,time
import numpy as np
import rebound
from scipy.spatial.distance import pdist
from itertools import combinations
H=Path(__file__).resolve().parent/'profiles'
S=H.parent.parent/'outputs'/'cd_profiles'
TAU=2*np.pi;AU=149597870700.;YR=365.25;MJ=1047.35
G=(TAU/YR)**2/MJ
t=np.array([float(r['bjd']) for r in csv.DictReader((H/'night.csv').open()) if r['name']=='standard'])
t-=t[0]
assert len(t)==22 and np.all(np.diff(t)>0.)
def toy(i,n,tag):
    # Keep the observed amplitudes, vary the conjunction longitude on an
    # edge-on circular grid. B subsystem total=31 Mjup, as in our fit.
    P=169.45;Pin=87.46
    mass=31.
    if tag.endswith('low'):mass=23.
    if tag.endswith('high'):mass=39.
    if tag.endswith('res'):Pin=P/2.
    k=246.45;kin=113.92;delta=(i+.5)*TAU/n
    def ratio(K,p):return K*(p*86400.)/(TAU*AU)/(G*mass*(p/TAU)**2)**(1./3.)
    return dict(Pb=P,Pin=Pin,mb=mass,frac=ratio(k,P),fin=ratio(kin,Pin),eb=0.,ciB=0.,phiB=0.,
                Kb=k,Kin=kin,g0=k,g1=0.,gx=kin*np.cos(delta),gy=-kin*np.sin(delta))
def setup(d,retro=False,single=False,precision=1.e-9):
    b=d['mb'];mo=d['frac']*b;pair=b-mo
    mi=d['fin']*b*(pair/b)**(2./3.)
    s=rebound.Simulation();s.G=G;s.integrator='ias15';s.ri_ias15.epsilon=precision
    s.add(m=pair if single else pair-mi)
    i=np.arccos(d['ciB'])
    if not single:
        s.add(m=mi,P=d['Pin'],inc=(np.pi-i) if retro else i,Omega=np.pi if retro else 0.,
           omega=np.arctan2(-d['gy'],d['gx'])+np.pi,M=0.)
    s.add(m=mo,P=d['Pb'],inc=i,e=d['eb'],omega=np.arctan2(-d['g1'],d['g0'])+np.pi,M=d['phiB'])
    s.move_to_com()
    ao=(G*b*(d['Pb']/TAU)**2)**(1./3.);ai=(G*pair*(d['Pin']/TAU)**2)**(1./3.)
    hill=.5*(ao+ai)*((mo+mi)/(3.*(pair-mi)))**(1./3.)
    assert 0.<ai<ao and hill>.0011
    return s,ao,ai,hill
def rv(d,t,inner=True):
    m=d['phiB']+TAU*t/d['Pb'];E=m.copy();e=d['eb']
    for _ in range(20):E-=(E-e*np.sin(E)-m)/(1.-e*np.cos(E))
    z=(d['g0']*(1.-e**2)*np.cos(E)+d['g1']*np.sqrt(1.-e**2)*np.sin(E))/(1.-e*np.cos(E))
    return z+inner*(d['gx']*np.cos(TAU*t/d['Pin'])+d['gy']*np.sin(TAU*t/d['Pin']))
def xyz(s):return np.array([p.xyz for p in s.particles])
def product(d,nyr,retro=False,precision=1.e-9):
    s,ao,ai,hill=setup(d,retro,False,precision=precision)
    initial=s.energy()
    ideal=rv(d,t)
    assert abs(s.particles[0].vz*AU/86400.-ideal[0])<1.e-5
    # A Hill-scale approach is a warning only. Continue until a much
    # smaller physical-length cut or a large excursion.
    s.exit_min_distance=hill;s.exit_max_distance=20.*ao
    fit=[];first=-1.;close='none';event='end'
    stops=np.r_[t,nyr*YR];assert stops[-1]>t[-1]
    for k,stamp in enumerate(stops):
        if k:
            while True:
                try:s.integrate(stamp)
                except rebound.Encounter:
                    u=pdist(xyz(s))
                    pair=['B-in','B-out','in-out'][np.argmin(u)]
                    if first<0.:
                        first=s.t;close=pair
                        s.exit_min_distance=.00105
                        if min(u)>.00105:continue
                    event='close_'+pair
                except rebound.Escape:event='far'
                break
        if event!='end':break
        if k<len(t):fit.append(s.particles[0].vz*AU/86400.)
    de=abs(s.energy()/initial-1.)
    assert de<.0001,de
    if len(fit)==len(t):
        r=np.array(fit)-ideal
        rms=r.std();m=np.max(abs(r-r.mean()))
    else:rms=m=np.nan
    # Instantaneous osculating orbits flag disruption and large changes.
    oi,oo=s.orbits()
    intact=event=='end' and 0.<oi.a<oo.a and max(oi.e,oo.e)<1.
    small=intact and max(abs(oi.a/ai-1.),abs(oo.a/ao-1.))<.2
    return dict(Pratio=d['Pb']/d['Pin'],Pin=d['Pin'],Pout=d['Pb'],Kout=d['Kb'],Kin=d['Kin'],
             spacing=(ao-ai)/hill,relative_phase=np.mod(np.arctan2(-d['gy'],d['gx'])-
                   (np.arctan2(-d['g1'],d['g0'])+d['phiB']),TAU),
             M=d['mb'],ecc=d['eb'],cos=d['ciB'],a_out=ao,a_in=ai,hill=hill,
             first_warning_d=first,approach=close,stop_d=s.t,outcome=event,
             ordered=int(intact),retained=int(small),efin_in=oi.e,efin_out=oo.e,
             afin_in=oi.a,afin_out=oo.a,energy_drift=de,n_rv=len(fit),rms_dv=rms,max_dv=m)
def check():
    tic=time.time()
    for i in range(8):
        d=toy(i,8,'grid')
        d.update(ciB=-.8+i*.2,eb=.05*i,phiB=1.17*i)
        d['frac']*=np.sqrt((1.-d['eb']**2)/(1.-d['ciB']**2))
        d['fin']/=np.sqrt(1.-d['ciB']**2)
        s=setup(d,single=True)[0];v=[]
        for u in t:
            s.integrate(u);v.append(s.particles[0].vz*AU/86400.)
        np.testing.assert_allclose(rv(d,t,False),v,atol=1.e-6,rtol=0.)
        a=product(d,15,bool(i%2));b=product(d,15,bool(i%2),1.e-11)
        if a['n_rv']==b['n_rv']==22:assert abs(a['rms_dv']-b['rms_dv'])<.005,(a,b)
    print('checked REBOUND',rebound.__version__,time.time()-tic,flush=True)
def run(ix,tags,batch,n,yr,key):
    tic=time.time();n0=len(tags);j,k=divmod(ix,n0)
    tag=tags[k];retro=tag.endswith('retro');rows=[]
    p=range(j*batch,min((j+1)*batch,n))
    if not tag.startswith('grid'):
        with np.load(S/f'draws_{tag}_mix.npz') as f:
            assert n<=len(f['row']) and str(f['case'])==tag
            a={k:v for k,v in f.items() if v.ndim}
    for i in p:
        d=toy(i,n,tag) if tag.startswith('grid') else {k:v[i] for k,v in a.items()}
        y=product(d,yr,retro)
        if not tag.startswith('grid'):assert np.isclose(y['spacing'],d['spacing'])
        rows.append(dict(case=tag,draw=i,N=n,years=yr,retro=int(retro),**y))
        if len(rows)%25==1:print(ix,i,y['outcome'],round(y['rms_dv'],3),round(time.time()-tic,3),flush=True)
    assert rows
    dst=H/'mutual';dst.mkdir(exist_ok=True)
    with (dst/('%s_%s_%03d.csv'%(key,tag,j))).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print('finished',len(rows),time.time()-tic,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:run(int(sys.argv[1]),sys.argv[2].split(','),*map(int,sys.argv[3:6]),sys.argv[6])
