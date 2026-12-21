"""Screen normalized posterior draws, not raw Gaia catalogue rows.
CSV columns: source_id,period_d,tp_bjd,e,inc_deg,omega_planet_deg,mstar_sun,mp_mj,rstar_sun,rp_rj.
Each source has equally weighted joint posterior draws; include both node branches
if unresolved. Times must already be converted to BJD_TDB. Output is preliminary.
"""
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

def predict(d,start,end):
    p,t,e,i,w,ms,mp,rs,rp=d
    if not (p>0 and 0<=e<1 and 0<=i<=180 and ms>0 and mp>=0 and rs>0 and rp>0):
        raise ValueError('Invalid posterior draw')
    i,w=np.deg2rad([i,w]); a=((ms+mp/1047.35)*(p/365.25)**2)**(1/3)
    R=rs*0.00465047; r=rp*0.000477895
    if a*(1-e)<=R+r: raise ValueError('Orbit intersects star')
    def sep(u):
        return a*(1-e*e)/(1+e*np.cos(u-w))*np.sqrt(np.cos(u)**2+np.sin(u)**2*np.cos(i)**2)
    # Observer-facing half orbit, relative planet convention z toward observer.
    grid=np.linspace(0,np.pi,129); j=np.argmin(sep(grid))
    u=minimize_scalar(sep,bounds=(grid[max(0,j-1)],grid[min(128,j+1)]),method='bounded').x
    b=sep(u)/R; k=r/R
    if b>=1+k: return []
    f=u-w; E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2))
    t0=t+p*((E-e*np.sin(E))%(2*np.pi))/(2*np.pi)
    dur=p/np.pi*R/a*np.sqrt(max(0,(1+k)**2-b*b))*np.sqrt(1-e*e)/(1+e*np.sin(w))
    return [(t0+n*p,dur,k*k) for n in range(int(np.ceil((start-t0)/p)),int(np.floor((end-t0)/p))+1)]

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('draws'); ap.add_argument('--start',type=float,required=True); ap.add_argument('--end',type=float,required=True); ap.add_argument('--bin-days',type=float,default=1); ap.add_argument('--out',default='windows.csv'); args=ap.parse_args()
    if args.end<=args.start or args.bin_days<=0: ap.error('invalid interval')
    df=pd.read_csv(args.draws,dtype={'source_id':str}); cols='period_d tp_bjd e inc_deg omega_planet_deg mstar_sun mp_mj rstar_sun rp_rj'.split(); rows=[]
    for sid,g in df.groupby('source_id'):
        events=[]; hits=0; N=len(g)
        for j,d in enumerate(g[cols].to_numpy(float)):
            if not np.isfinite(d).all(): raise ValueError('Nonfinite draw')
            ev=predict(d,args.start,args.end); hits+=bool(ev)
            events.extend((j,*v) for v in ev)
        if not events: continue
        v=pd.DataFrame(events,columns=['draw','t','duration','depth']); v['bin']=np.floor((v.t-args.start)/args.bin_days).astype(int)
        for b,h in v.groupby('bin'):
            rows.append(dict(source_id=sid,bin_start=args.start+b*args.bin_days,bin_end=min(args.end,args.start+(b+1)*args.bin_days),p_any=hits/N,p_mid_in_bin=h.draw.nunique()/N,t_median=h.t.median(),duration_h=24*h.duration.median(),depth_proxy=h.depth.median(),n_draws=N))
    pd.DataFrame(rows,columns='source_id bin_start bin_end p_any p_mid_in_bin t_median duration_h depth_proxy n_draws'.split()).sort_values('p_mid_in_bin',ascending=False).to_csv(args.out,index=False)
if __name__=='__main__': main()
