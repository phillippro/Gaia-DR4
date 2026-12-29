"""Export compact measurements and response functions for SN 2015da.
Native units: G electron/s, g,r,i,W1,W2 mJy and RP blend F14.
"""
from pathlib import Path
import hashlib, csv,sys,os
import numpy as np
import pandas as pd
from scipy.constants import c,h,k,sigma,parsec
from astropy.io import fits
root=Path(__file__).resolve().parent
target=root/'tmp'/'regenerated'
target.mkdir(exist_ok=True,parents=True)
os.chdir(target)
src=root.parent/'iin_review_v2'
sys.path.insert(0,str(src))
from measure import DA,SN,extinction,filt,observations,phase,flux_per_line
from delays import obs
z=SN[DA][1]
cm=53.2*parsec*1.e8
norm=4*np.pi*cm**2
f14=1.e43/norm/1e-14
bands=['G','g','r','i','Ha','W1','W2']
def A(w):
    x=1.e4/w
    y=(.574*3.1-.527)*x**1.61
    a=(x>=1.1)&(x<=3.3)
    y[a]=extinction(w[a])
    assert np.all(x<=3.3)
    return y
def logflux(b,T,dust=False):
    w,r,zp,_=filt(b)
    pr=r>0
    w=w[pr];r=r[pr]
    lm=w*1.e-10/(1+z)
    # Spectral distribution per observed Angstrom normalized to Lbol = 1e43 erg/s
    q=np.pi*(2*h*c**2/lm**5)/np.expm1(np.minimum(690.,h*c/k/(T[:,None]*lm)))/(sigma*T[:,None]**4)
    flux=q*1e-10/(1+z)*(1.e43/norm)
    if b in ('g','r','i'):
        ref=1.e-26*c*1e10/w**2;scale=1.
    else:
        v=fits.getdata(src/'data/alpha_lyr_stis_011.fits',1)
        ref=np.interp(w,v['WAVELENGTH'],v['FLUX'])
        scale=1.e3*zp if b!='G' else 10**(.4*observations()[1])
    f=flux@(r*(scale/(r@ref)))
    if b in ('W1','W2'):return np.log(f),np.zeros_like(f),0.
    a=A(w)
    def signal(eb):return np.log(flux@(r*10**(-.4*a*eb)*(scale/(r@ref))))
    y0=signal(.98);s=(signal(.99)-signal(.97))/.02
    err=max(np.max(abs(signal(e)-y0-s*(e-.98))) for e in [.68,1.28])
    return y0,s,err

def group(tab):
    df=pd.DataFrame(tab,columns=['t','y','err']).sort_values('t')
    grouped=[]
    for _,g in df.groupby(np.floor(df.t/15.)):
        grouped.append([g.t.mean(),g.y.mean(),max(np.linalg.norm(g.err)/len(g),0 if len(g)==1 else g.y.std()/np.sqrt(len(g)))])
    return grouped
rows=[]
def add(b,arr):
    for t,y,err in arr:rows.append((t,bands.index(b),y,err))
p=pd.read_csv(src/'data/SN2015da.csv')
for b in 'gri':
    u=p[(p.band==b)&(p.is_limit==0)&(p.mag_err>0)]
    assert (u.system=='AB').all()
    f=3631e3*10**(-.4*u.mag)
    add(b,group(zip(phase(u.mjd,DA),f,.4*np.log(10)*f*u.mag_err)))
phot,_=observations()
p=phot[phot.target_name==DA]
add('G',group(zip(phase(p.g_mjd,DA),p.g_flux,p.g_flux_error)))
line=pd.read_csv(src/'results/paired_rp_visits.csv')
gfac=pd.read_csv(src/'results/G_share.csv').query('name==@DA').G_rate.iloc[0]
add('Ha',group(zip(line.t,line.blend/gfac,line.eblend/gfac)))
t,_,_,y,V=obs(.05,'forced',0.)
assert len(t)==19 and np.allclose(V[:19,19:],0.)
for j,b in enumerate(['W1','W2']):add(b,zip(t,y[j],np.sqrt(np.diag(V)).reshape(2,-1)[j]))
data=pd.DataFrame(sorted(rows),columns=['day','band','flux','error'])
assert data.day.min()>0 and (data.error>0).all() and np.isfinite(data.values).all()
print(data.groupby('band').agg({'day':['min','max','count'],'flux':['min','max']}))
data['channel']=[bands[i] for i in data.band]
data.to_csv('measurements.csv',index=False)
# Correlated scan/template noise + 5% visit term, 5% common offsets per band,
# and a model discrepancy term. Correlations are preserved in the IR likelihood.
M=[]
for mult in [1.,1.7]:
    for j in range(2):
        C=V[j*19:(j+1)*19,j*19:(j+1)*19]+np.diag((.18*mult*y[j])**2)+np.outer(y[j],y[j])*(.05*.4*np.log(10))**2
        L=np.linalg.cholesky(C)
        M.append(np.linalg.inv(L))
        assert np.max(abs(M[-1]@C@M[-1].T-np.eye(19)))<1e-10
T=np.geomspace(3000,35000,121)
Td=np.geomspace(80,2000,121)
out=[]
for b in ['G','g','r','i','W1','W2']:
    a,s,e=logflux(b,T)
    print(b,'maximum extinction log error',e)
    out.extend([a,s])
    if b=='G':
        print('Gaia Halpha response empirical vs filter',gfac,flux_per_line(DA,b)/(1e3*filt('G')[2]*10**(-.4*observations()[1])))
for b in ['W1','W2']:out.append(logflux(b,Td,True)[0])
ext=float(extinction(np.array([6564.6*(1+z)]))[0])
line_conv=[gfac]+[flux_per_line(DA,b) for b in ['g','r','i']]
with open('inputs.dat','w') as file:
    print(len(rows),len(T),f14,ext,*line_conv,file=file)
    for x in sorted(rows):print(*x,file=file)
    np.savetxt(file,np.array(out),fmt='%.13g')
    np.savetxt(file,np.vstack(M),fmt='%.13g')
paths=['data/'+p for p in ['SN2015da.csv','phot.csv','forced_visits.csv','ir_dates.csv','image_log.csv','GAIA4.G.xml','SDSS_g.xml','SDSS_r.xml','SDSS_i.xml','alpha_lyr_stis_011.fits','WISE_W1.xml','WISE_W2.xml','rp_spectra.csv']]+['results/G_share.csv','results/paired_rp_visits.csv','measure.py','thermal.py','delays.py','partition.py']
with open('provenance.csv','w') as f:
    o=csv.writer(f);o.writerow(['input','sha256'])
    for p in paths:o.writerow([p,hashlib.sha256((src/p).read_bytes()).hexdigest()])
for name in ['inputs.dat','measurements.csv','provenance.csv']:
    ref=root/name
    if not ref.exists():
        print('Generated',target/name)
    elif name=='inputs.dat':
        a,b=[np.fromstring(p.read_text(),sep=' ') for p in (ref,target/name)]
        np.testing.assert_allclose(a,b,rtol=5.e-10,atol=1.e-11)
        print('Rebuilt numerical inputs',len(a),'maximum absolute discrepancy',np.max(np.abs(a-b)))
    elif name=='measurements.csv':
        pd.testing.assert_frame_equal(pd.read_csv(ref),pd.read_csv(target/name),rtol=1.e-9,atol=1.e-10)
    else:
        assert (target/name).read_text()==ref.read_text()
print('No frozen run files changed.')
