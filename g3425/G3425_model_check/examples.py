"""Derived quantities for the 2026-12-19 note. Run after run.py."""
import pandas as pd,numpy as np
from astropy.io import fits
from scipy.optimize import brentq
from math import pi
d=pd.read_csv('full.csv')
def flux(T,g):
 val=0
 for a,b in [('ckp00',.76),('ckm05',.24)]:
  def interp(k):
   ff=fits.getdata(a+'/'+str(k));wl=ff['WAVELENGTH']
   return ff[g][(wl>=5000)&(wl<=5200)].mean()
  k=int(T//250)*250;val+=b*np.interp(T,[k,k+250],[interp(k),interp(k+250)])
 return val
for row in d.iloc[:6].itertuples():
 q=row.m1/row.m2;a=((row.m1+row.m2)*(row.P/365.25)**2)**(1/3);rl=a*(1-row.e)*.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
 fblue=row.r_ms**2*flux(row.t_ms,'g40')/(row.r**2*flux(row.t,'g25')) if row.scenario=='mix' else np.nan
 print(row.cal,row.scenario,'RL(Rsun), R/RL, angular radius(mas), f_blue(mix only)',rl*215,row.r/(rl*215),row.r*row.pi/215,fblue)
mix=d.iloc[0]
for P in [5,10,30]:
 a=(mix.m2*(P/365.25)**2)**(1/3);av=a*mix.m_dark/mix.m2
 print(P,'days, K/sin i, microas',2*pi*av*149597870.7/(P*86400),1000*av*mix.f/(1+mix.f)*mix.pi)
s=pd.read_csv('p0.00.csv.gz')
for low in [2.2,2.5]:
 print('min L',low,s[(s.ph==0)&(s.m>low)&(s.m<low+.1)].l.min())
x=brentq(lambda u:u**3/(u+1.63)**2-1.078/.983**3,.1,10)
print('M2,K2',x,22.83*1.63/x)
