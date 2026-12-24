from pathlib import Path
import sys,csv
import numpy as np
from astropy.table import Table
HERE=Path(__file__).resolve().parent
WORK=HERE.parent/'work'
ESA=WORK/'inference'
sys.path.insert(0,str(ESA/'gaia-supdate-main'/'src'))
from gaiasupdate.solver import DesignEquation
cat=lambda name: next(csv.DictReader(open(ESA/(name+'.csv'))))
d=Table.read(WORK/'epoch.xml',format='votable')
for k in d.colnames:
    a=np.ma.concatenate([np.ma.atleast_1d(x) for x in d[k]]) if np.ndim(d[k])>1 or d[k].dtype==object else d[k]
    clean=np.asarray(np.ma.asarray(a).compressed())
    print(k,d[k].unit,clean.shape,np.nanpercentile(clean.astype(float),[0,50,100]))
def col(k):
    return np.concatenate([np.ma.filled(np.atleast_1d(x).astype(float),np.nan) if np.size(x)>1 else np.repeat(float(x),len(m)) for x,m in zip(d[k],d['used_by_agis_al'])])
good=np.concatenate([np.ma.filled(t,False) for t in d['used_by_agis_al']])
def test():
    T=(col('obs_time_tcb')+col('obs_time_bary_corr'))/86400e9/365.25-7.5
    y=col('centroid_pos_al')
    err=col('centroid_pos_error_al')
    u=np.deg2rad(col('scan_pos_angle'))
    k=5.051237*86400*365.25/149597870.7*23.82/206264806.247
    X=np.array([np.sin(u),np.cos(u),col('parallax_factor_al'),np.sin(u)*T,np.cos(u)*T,col('colour_factor_al'),.5*T*T*np.sin(u),.5*T*T*np.cos(u),T**3/6*np.sin(u),T**3/6*np.cos(u)]).T
    X[:,2:5]/=(1+k*T[:,None])
    print('shape',X.shape,'n good',good.sum())
    for n in [6,10]:
        for ex in [None,float(d['agis_source_excess_noise'][0])]:
            A=DesignEquation(dict(design_matrix_coefficients=X[good,:n],dependent_variable=y[good],dependent_variable_error=err[good],gaussian_priors=np.array([None]*5+[.085e-3]+[None]*(n-6))))
            totalvar=err[good]**2+ex**2 if ex else None
            r=A.solve(solver='agis',total_variance=totalvar)
            print(n,ex,r['parameters'],r['n_measurements'],r['excess_noise'],np.sum((r['residuals']/err[good][r['index_keep']])**2))
    for name in ['all_source_astrometry','nss_acceleration_astro']:
        c=cat(name)
        print(name,'CATALOG',[(float(c['ra'])-d['ra0'][0])*3.6e6*np.cos(np.deg2rad(d['dec0'][0])),(float(c['dec'])-d['dec0'][0])*3.6e6],c['parallax'],c['pmra'],c['pmdec'],c['pseudocolour'],c['astrometric_excess_noise'])
test()
