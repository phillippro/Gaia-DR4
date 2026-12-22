"""Conditional geometry near AF1/AF2, asteroid 1527.
Usage: python edge1527.py external.csv
Uses the stellar covariance and formal Horizons ellipse and measured stellar AF1-2 times from the joint stellar audit.
"""
import csv
import sys
from pathlib import Path
import numpy as np
from astropy.time import Time

HERE=Path(__file__).resolve().parent

def read(f):
    with open(f) as stream:
        return list(csv.DictReader(stream))


def covariance(star,row):
    keys=['ra','dec','parallax','pmra','pmdec']
    err=np.array([float(star[k+'_error']) for k in keys])
    c=np.eye(5)
    for i,k in enumerate(keys):
        for j,l in enumerate(keys[i+1:],i+1):
            c[i,j]=c[j,i]=float(star[k+'_'+l+'_corr'])
    c=c*err[:,None]*err[None,:]
    a,d=np.deg2rad([float(star['ra']),float(star['dec'])])
    x,y,z=[float(row[k+'_gaia']) for k in 'xyz']
    px=x*np.sin(a)-y*np.cos(a)
    py=(x*np.cos(a)+y*np.sin(a))*np.sin(d)-z*np.cos(d)
    t=(float(row['epoch'])-0.0)/365.25+2010.-float(star['ref_epoch'])
    h=np.array([[1.,0.,px,t,0.],[0.,1.,py,0.,t]])
    phi=np.deg2rad(float(row['theta_east_to_north_deg']))
    q=np.array([[np.cos(phi),-np.sin(phi)],[np.sin(phi),np.cos(phi)]])
    axes=np.array([float(row[k]) for k in ['axis_a_3sigma_mas','axis_b_3sigma_mas']])/3.
    return h@c@h.T, q@np.diag(axes**2)@q.T


def run(path,n=500000):
    star=read(HERE/'star1527.csv')[0]
    sso=sorted(read(HERE/'full1527.csv'),key=lambda r:float(r['epoch']))
    row=next(r for r in read(path) if r['number_mp']=='1527' and
             r['star']==star['source_id'] and r['transit_id']==sso[0]['transit_id'])
    assert [int(r['observation_id'])%10 for r in sso]==[2,3,4,5,6]
    t0=float(row['epoch'])
    dt=np.array([(float(r['epoch'])-t0)*86400 for r in sso])
    samples=read('results/contact.csv')
    af={int(i['af']):float(i['tcb_s'])-t0*86400 for i in samples if int(i['number_mp'])==1527}
    dt1=af[1]
    T=4494*0.0009828
    pos,ext=covariance(star,row)
    v=np.array([float(row[k]) for k in ['jpl_vx_mas_s','jpl_vy_mas_s']])
    norm=np.linalg.norm(v)
    perp=np.array([v[1],-v[0]])/norm
    b0=float(row['b_signed_mas'])
    tca=float(row['tca_offset_s'])
    rad0=float(row['radius_mas_ext'])
    sd=rad0*float(row['diameter_err_km'])/float(row['diameter_km'])
    f=float(row['f'])
    rng=np.random.default_rng(1527)
    rad=rng.normal(rad0,sd,n)
    z=rng.normal(size=(2,n))
    epoch=Time(2455197.5,t0+tca/86400,format='jd',scale='tcb')
    print('TCB(Gaia) days since J2010.0',t0+tca/86400,'UTC',epoch.utc.isot)
    print('Cross 1σ star / JPL',np.sqrt(perp@pos@perp),np.sqrt(perp@ext@perp))
    print('Stellar AF2 begins',af[2]-T/2,'stellar AF1 ends',dt1+T/2)
    print('Flags',[r['astrometric_outcome_ccd'] for r in sso])
    result=[]
    for add in [0.,0.5,1.,2.,5.]:
        cov=pos+ext+np.eye(2)*add**2
        delta=np.linalg.cholesky(cov)@z
        b=b0+perp@delta
        tc=tca-v@delta/norm**2
        half=np.sqrt(np.maximum(rad**2-b**2,0))/norm
        hit=half>0.
        def overlap(t):
            return np.maximum(0.,np.minimum(tc+half,t+T/2)-np.maximum(tc-half,t-T/2))
        proxy=overlap(dt1)
        recorded=overlap(af[2])
        row_out=dict(floor_mas=add,n=n,cross_sigma_mas=np.sqrt(perp@cov@perp),
                     tca_sigma_s=np.sqrt(v@cov@v)/norm**2,
                     p_cross=hit.mean(),p_overlap_af2=(recorded>0).mean(),
                     p_overlap_af1=(proxy>0).mean(),
                     median_chord_given_cross_s=np.median(2*half[hit]),
                     median_fullblend_af1_ppm_if_cross=np.median(proxy[hit])/T/(1+f)*1e6,
                     p_fullblend_above_10pct=(np.maximum(proxy,recorded)/T/(1+f)>=0.1).mean())
        print({k:round(float(v),8) for k,v in row_out.items()})
        result.append(row_out)
    with open('results/edge1527.csv','w',newline='') as output:
        w=csv.DictWriter(output,fieldnames=result[0]);w.writeheader();w.writerows(result)


if __name__=='__main__':
    run(sys.argv[1])
