"""A minimal independent calculation of the Letter's main result.

Uses only the Python standard library and four text files. Run from any directory.
All internal quantities are SI. The formulas apply to the *excess* over unlensed
light from a thermal surface behind an isolated positive lens. The default
uses a point mass. Optional binary results use the same total mass.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from collections import defaultdict

DATA=Path(__file__).resolve().parent.parent/'data'
PC=3.085677581491367e16
GM_SUN=1.3271244e20
C=299792458.0
KB=1.380649e-23
SB=5.670374419e-8
MICROJY=1.e-32  # W m^-2 Hz^-1
FLUX19=3631.e6*10**(-.4*19)
def table(name):
    with (DATA/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def measure(band='r'):
    """Construct the contrast from individual retained PSF fits, without light-curve fits."""
    cfg=json.loads((DATA/'settings.json').read_text())
    factors={v['band']:float(v['scale']) for v in table('image_validation.csv')}
    p=cfg['kernels']['archive']
    data=[]
    for r in table('reduction_forced.csv'):
        t=float(r['t'])
        if r['use']!='1' or r['band']!=band or not (-40<=t<15 or 40<=t<52):
            continue
        y=float(r['target_flux'])*FLUX19
        e=float(r['target_err'])*FLUX19*factors[band]
        data.append((t,r['field'],y,e))
    groups=defaultdict(float)
    for t,f,y,e in data:groups[t>=40,f]+=1./e**2
    common={f for flag,f in groups if (not flag,f) in groups}
    data=[q for q in data if q[1] in common]
    total=sum(groups[True,f] for f in common)
    weight=[]
    for t,f,y,e in data:
        k=1 if t>=40 else -groups[True,f]/groups[False,f]
        weight.append(k/(total*e*e))
    assert abs(sum(weight))<1.e-10 and abs(sum(map(abs,weight))-2)<1.e-10
    peak=sum(max(w,0.)*q[2] for w,q in zip(weight,data))
    base=-sum(min(w,0.)*q[2] for w,q in zip(weight,data))
    var=sum((w*q[3])**2 for w,q in zip(weight,data))
    scale=p['sigma']*({'r':625.,'g':480.}[band]/625.)**(-p['beta'])
    for w,(t,*_) in zip(weight,data):
        for v,(u,*_) in zip(weight,data):
            dt=abs(t-u)
            night=math.floor(t+.5)==math.floor(u+.5)
            cov=(.007**2*night+scale**2*math.exp(-dt/p['tau'])+
                 p['colour']**2*math.exp(-dt/p['tc']))
            var+=w*v*FLUX19**2*cov
    return dict(peak_n=sum(w>0 for w in weight),reference_n=sum(w<0 for w in weight),
          peak_ujy=peak,reference_ujy=base,contrast_ujy=peak-base,sd_ujy=math.sqrt(var))

def calculate(delta_ujy,mass_solar=.10,dls_kpc=20.,lum_erg_s=1.e48,z=.4384858,
              distance_mpc=1206.1005241191408,dl_ratio=1.,band='r'):
    """Use actual angular-diameter distances. dl_ratio is D_l/D_s, with 1 for a host lens."""
    required=[delta_ujy,mass_solar,dls_kpc,lum_erg_s,distance_mpc,dl_ratio]
    if not all(math.isfinite(v) and v>0 for v in required) or not (math.isfinite(z) and z>=0):
        raise ValueError('All scales must be finite and positive. Redshift must be finite and nonnegative.')
    if band not in 'griG' or len(band)!=1:raise ValueError('Supported bands are g, r, i and Gaia G.')
    response=table('responses.csv')
    norm=math.fsum(float(r[band]) for r in response)
    inv_square=math.fsum(float(r[band])/(float(r['nm'])*1.e-9)**2 for r in response)/norm
    coeff=2*KB*inv_square/(1.+z)
    d=distance_mpc*1.e6*PC
    re=math.sqrt(4*GM_SUN*mass_solar/C**2*dls_kpc*1000.*PC/dl_ratio)
    j43=math.pi*2**(1./3)*math.gamma(5./6)*math.gamma(2./3)/math.gamma(1.5)
    fs=coeff*(j43*re**2)**.75*(lum_erg_s/1.e7/(4*SB))**.25/d**2/MICROJY
    frac=fs/delta_ujy
    return dict(band=band,flux_increase_ujy=delta_ujy,lens_solar=mass_solar,Dls_kpc=dls_kpc,
        Dl_over_Ds=dl_ratio,Ds_Mpc=distance_mpc,z=z,J_4_3=j43,Einstein_source_cm=re*100,
        thermal_ceiling_erg_s=lum_erg_s,flux_bound_ujy=fs,bound_over_observed=frac,
        required_Liso_erg_s=lum_erg_s/frac**4,
        required_M_Dls_Ds_over_Dl_solar_kpc=mass_solar*dls_kpc/dl_ratio/frac**(4./3),
        required_Einstein_source_cm=re*100/frac**(2./3))
def point_disk(point, rho):
    """Maximal 4/3 moment over a disk of radius rho in source Einstein units.

    The point-lens excess decreases radially. A disk centered on the lens
    therefore maximizes the integral. Integrate the incomplete beta function
    on its shorter interval by a positive convergent power series. For
    x<=1/2 each term is at most half its predecessor.
    """
    if not (math.isfinite(rho) and rho > 0.):
        raise ValueError('The source radius must be finite and positive.')
    def beta_part(x, a, b):
        term = 1./a
        terms = [term]
        for k in range(1, 65):
            term *= x * ((k-b)/k) * ((a+k-1)/(a+k))
            terms.append(term)
        return x**a * math.fsum(terms)
    full = point['J_4_3']
    arg = -4*math.asinh(rho/2)
    scale = math.pi * 2**(1/3)
    if arg >= -math.log(2):
        moment = scale * beta_part(-math.expm1(arg), 2/3, 5/6)
    else:
        moment = full - scale * beta_part(math.exp(arg), 5/6, 2/3)
    cap = point['flux_bound_ujy'] * (moment/full)**.75
    return dict(max_source_radius_in_Einstein_units=rho,
                source_radius_cm=point['Einstein_source_cm']*rho,
                moment_bound=moment, flux_bound_ujy=cap,
                bound_over_observed=cap/point['flux_increase_ujy'])

def binary_caps(point,rho=None):
    """Re-evaluate the appendix constants in SI with no image or timing solver."""
    def answer(j):
        f=point['flux_bound_ujy']*(j/point['J_4_3'])**.75
        ratio=f/point['flux_increase_ujy']
        return dict(moment_bound=j,flux_bound_ujy=f,bound_over_observed=ratio,
                    required_Liso_erg_s=point['thermal_ceiling_erg_s']/ratio**4)
    # Appendix A. Solve the area inequality in sqrt(area) at each node.
    # Rationalize the difference in the exact inverse-square integral as
    # very small nodes would otherwise lose precision.
    h, steps = .2, 256
    upper = []
    for i in range(1, steps+1):
        t = h * (i/steps)**6
        lo, hi = math.sqrt(1-t), math.sqrt(1+t)
        inverse = 16*math.pi*t / ((hi+lo)*hi*lo)
        a = .6*math.sqrt(2*inverse)
        b = math.sqrt(2*inverse*math.pi/(24*lo))
        area = ((a+math.sqrt(a*a+4*b))*.5)**2
        upper.append(area/math.sqrt(t))
    j = 5**(1/3)*(2*math.pi*h**(-1/3) + 2*h**(1/6)*math.fsum(upper)/steps)
    data=dict(total_mass_solar=point['lens_solar'],all_mass_ratios_and_separations=answer(j))
    if rho is not None:
        if not 0<rho<=.003:raise ValueError('Wide-binary radius must be in (0, 0.003].')
        # Integrate |D|^(-1/3) on a centered interval of diameter 2 rho / 1.52.
        radial=3*(rho/1.52)**(2/3)/3.2**(1/3)
        region=1.13*math.pi*.82*radial
        far=5*math.pi*rho*rho*20**(4/3)
        disk=answer(5**(1/3)*(region+far))
        data['compact_source_wide_binary']=dict(
            q_min=.94,q_max=1.,s_min=2.45,s_max=2.57,max_source_radius_in_Einstein_units=rho,**disk)
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--band',choices=list('griG'),default='r')
    p.add_argument('--delta-ujy',type=float,help='Excess flux density to be explained. Default uses the ZTF r or g exposures.')
    p.add_argument('--mass-solar',type=float,default=.10)
    p.add_argument('--dls-kpc',type=float,default=20.)
    p.add_argument('--lum-erg-s',type=float,default=1.e48)
    p.add_argument('--z',type=float,default=.4384858)
    p.add_argument('--distance-mpc',type=float,default=1206.1005241191408,help='Source angular-diameter distance.')
    p.add_argument('--dl-ratio',type=float,default=1.,help='Angular-diameter distance ratio D_l/D_s.')
    p.add_argument('--point-radius',type=float,help='Also bound a thermal map inside a disk of this radius in Einstein units for a single lens.')
    p.add_argument('--binary',action='store_true',help='Also evaluate the isolated-binary bound for this total mass.')
    p.add_argument('--wide-radius',type=float,help='Also bound a thermal map within a disk of this radius in total-mass Einstein units (0 < rho <= 0.003, 0.94 <= q <= 1, 2.45 <= s <= 2.57).')
    o=vars(p.parse_args())
    disk=o.pop('point_radius')
    if disk is not None and not (math.isfinite(disk) and disk>0):p.error('Supply a positive finite point-lens source radius.')
    binary=o.pop('binary')
    rho=o.pop('wide_radius')
    if rho is not None and not 0<rho<=.003:p.error('Supply a positive wide radius no larger than 0.003.')
    output={}
    if o['delta_ujy'] is None:
        if o['band'] not in ['g','r']:p.error('Please supply --delta-ujy for this band.')
        output['ZTF']=measure(o['band'])
        o['delta_ujy']=output['ZTF']['contrast_ujy']
    output['point_lens']=calculate(**o)
    if disk is not None:output['point_lens_disk']=point_disk(output['point_lens'],disk)
    if binary or rho is not None:output['binary']=binary_caps(output['point_lens'],rho)
    print(json.dumps(output,indent=2,allow_nan=False))
if __name__=='__main__':main()
