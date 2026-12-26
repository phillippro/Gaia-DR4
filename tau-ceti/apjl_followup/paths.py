"""Shared file conventions. Keep 64-bit Gaia IDs as strings."""
from pathlib import Path
import hashlib
import os
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
BASE=R.parent
UP=BASE/'independent_validation'
GEO=BASE/'orbit_geometry'
RAW=R/'raw'
OUT=R/'out'
FIG=R/'figures'
TMP=R/'tmp'
for d in [RAW,OUT,FIG,TMP]:d.mkdir(exist_ok=True)
TYPES=dict(source_id=str,solution_id=str,transit_id=str,flags=str)
def read(fn,cols=None):
    return pd.read_csv(fn,dtype=TYPES,sep='\t' if str(fn).endswith('.tsv') else ',',usecols=cols,low_memory=False)
def inp(key,cols=None):return read(RAW/(key+'.csv'),cols)
def out(key):return read(OUT/(key+'.tsv'))
def save(key,data,digits=13):
    tab=pd.DataFrame(data)
    tab.to_csv(OUT/(key+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.'+str(digits)+'g')
    return tab
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<18),b''):h.update(chunk)
    return h.hexdigest()
def central(a):return (a>=310)&(a<410)
def window(a):return (a>=210)&(a<510)
def Gzone(g):return (g>=2.81)&(g<=3.81)
def Czone(c):return (c>=.545)&(c<=1.545)
Y=365.25
EPOCH=2451545.+17.5*Y
AU=149597870700.
KFAC=2*np.pi*AU/86400.
PILOTS={'Tau Ceti':(8102,10700,'2452378776434477184'),
        'Delta Pav':(99240,190248,'6427464123776727168'),
        'Beta Hyi':(2021,2151,'4683897617110115200'),
        'Tabit':(22449,30652,'3288921720025503360'),
        'Rana':(17378,23249,'5164120762333028736')}
GIANTS={112724:'2211820991085587584',68895:'6270558110774003968',83000:'4444057469252265984'}

