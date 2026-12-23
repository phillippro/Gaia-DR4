"""Interpret the HIP 70253 point at the host distance under explicit field-dwarf hypotheses."""
from pathlib import Path
import argparse, hashlib, requests
import pandas as pd
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u

P = Path(__file__).resolve().parent
R = P.parent.parent
BH = "https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/BHAC15_iso.CIT2"
HASH = "3a3969df115544cb5a6e05be092ae776549c094d2b8a91128eb4b7877fde95c0"
def bhac(path):
    if path:
        body = Path(path).read_bytes()
    else:
        r = requests.get(BH,timeout=60)
        r.raise_for_status()
        body = r.content
    if hashlib.sha256(body).hexdigest()!=HASH:
        raise ValueError("Check BHAC15 release and photometric column definitions")
    age = None
    data = []
    for line in body.decode().splitlines():
        if "t (Gyr)" in line:
            age = float(line.split("=")[-1])
        if age in (1.,5.,10.) and line.strip() and not line.lstrip().startswith('!'):
            vals = line.split()
            data.append([age,float(vals[0]),float(vals[13])])
    return pd.DataFrame(data,columns=['age','mass','Mll'])

def mann(MK):
    # Mann et al. 2019, Table 6. Polynomial in absolute Ks, no metallicity term.
    a = [-.642,-.208,-.000843,.00787,.000142,-.000213]
    return 10**np.polynomial.polynomial.polyval(MK-7.5,a)

def background(b, epoch, east, north):
    ra,dec = np.radians([b.ra,b.dec])
    unit = np.array([[-np.sin(ra),np.cos(ra),0],
                     [-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)]])
    def earth(t):
        return get_body_barycentric('earth',t).xyz.to_value(u.au)
    records = []
    for label,t in [('2MASS',Time('1999-03-14')),('GaiaDR3',Time(2016.,format='jyear')),
                    ('GaiaDR4',Time(2017.5,format='jyear')),('Keck',epoch),
                    ('future',Time('2027-02-12')),('future',Time('2028-02-12'))]:
        # Reference Gaia catalogues are at barycentric positions.
        dest = np.zeros(3) if label.startswith("Gaia") else earth(t)
        dx,dy = (np.array([east,north]) + (epoch.jyear-t.jyear)*np.array([b.pmra,b.pmdec])
                 + b.parallax * (unit @ (dest-earth(epoch))))
        records.append([label,t.jyear,dx,dy,np.hypot(dx,dy),np.degrees(np.arctan2(dx,dy))%360])
    pd.DataFrame(records,columns=['epoch_label','jyear','east_mas','north_mas','rho_mas','PA_deg']).to_csv(
        P/'stationary_background.csv',index=False,float_format='%.8f')

def run(args):
    b = pd.read_csv(R/'parent.csv').set_index('hip').loc[70253]
    rng = np.random.default_rng(70253)
    n = 200000
    plx = rng.normal(b.parallax,b.parallax_error,n)
    sep = rng.normal(args.rho,30,n)/plx
    DM = 10 - 5*np.log10(plx)
    Ks = rng.normal(6.644,.016,n)
    dL = rng.normal(args.contrast,args.sigma,n)
    c1 = rng.normal(.03,.08,n) # approximate primary Ks - L'
    c2 = rng.normal(.42,.15,n) # Leggett et al., field-dwarf colour uncertainty
    dK = dL + c2 - c1
    K1 = Ks+2.5*np.log10(1+10**(-.4*dK))
    L2 = K1 - c1 + dL - DM
    MK = L2 + c2
    samples = dict(separation_au=sep, M_Lprime_2=L2, delta_Ks=dK, M_Ks_2=MK)
    for ofs in [0,-.25,.25]:
        k = MK+ofs
        valid = (k>4.0)&(k<11.)
        samples[f'Mann_Msun_dMK_{ofs:+.2f}'] = mann(k[valid])*(1+rng.normal(0,.03,sum(valid)))
    if not args.no_bhac:
        tracks = bhac(args.track)
        for age,t in tracks.groupby('age'):
            samples[f'BHAC15_Msun_{age:.0f}Gyr'] = np.interp(L2,t.Mll.values[::-1],t.mass.values[::-1],left=np.nan,right=np.nan)
    table = []
    for key,v in samples.items():
        table.append([key,np.isfinite(v).sum(),*np.nanquantile(v,[.025,.16,.50,.84,.975])])
    t = pd.DataFrame(table,columns=['quantity','n_used','p025','p16','p50','p84','p975'])
    print(t.to_string(index=False))
    t.to_csv(P/'lprime_mass.csv',index=False,float_format='%.8g')
    th = np.deg2rad(args.pa)
    background(b,Time('2022-02-12T15:25:00'),args.rho*np.sin(th),args.rho*np.cos(th))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--contrast',type=float,default=5.233)
    parser.add_argument('--sigma',type=float,default=.4)
    parser.add_argument('--rho',type=float,default=747.67)
    parser.add_argument('--pa',type=float,default=174.72)
    parser.add_argument('--track',help='path to BHAC15_iso.CIT2, downloaded if omitted')
    parser.add_argument('--no-bhac',action='store_true',help='offline empirical and background branches')
    run(parser.parse_args())
