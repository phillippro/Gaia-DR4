import pandas as pd
import numpy as np
SNe={'SN2017hcc':(2421760195100133632,58027.4,.0168,'hcc'),
     'SN2015da':(1496996424227576192,57030.445,.0067,'da')}
def phase(mjd,name):
    _,start,z,_=SNe[name]
    return (mjd-start)/(1+z)
phot=pd.read_csv('inputs/phot.csv').set_index('transit_id')
phot['t']=np.nan
for name,(sid,*_) in SNe.items():
    sel=phot.source_id==sid
    phot.loc[sel,'t']=phase(phot.loc[sel,'g_mjd'],name)
    assert all(phot.loc[sel,'target_name']==name)
def ground(name):
    d=pd.read_csv('inputs/'+name+'.csv')
    d['t']=phase(d.mjd,name)
    return d[(d.is_limit==0)&(d.mag_err>0)].sort_values('t').copy()
