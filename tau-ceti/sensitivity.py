"""Reproduce fixed-period geometry and delete-one-group diagnostics, not detection significance."""
import numpy as np
import pandas as pd
import argparse
from pathlib import Path

def analyze(d):
    d=d.sort_values('time')
    t,s,p=d.time.values,d.angle.values,d.parallax_factor_al.values
    groups=np.cumsum(np.r_[True,np.diff(t)*365.25>7])
    xy=np.column_stack((np.sin(s),np.cos(s)))
    h=np.column_stack((xy,t[:,None]*xy))
    def residual(x,y):
        return y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    u=residual(h,p)
    if np.linalg.norm(u)<1e-10:
        raise ValueError('Degenerate parallax factor')
    rows=[]
    for period in [160,365.25,385.2,642]:
        phase=2*np.pi*365.25*t[:,None]/period
        v=np.column_stack((xy*np.cos(phase),xy*np.sin(phase)))
        corr=np.sqrt(max(0,1-np.sum(residual(residual(h,v),u)**2)/(u@u)))
        for col in ['r','weighted']:
            y=d[col].values
            for offset in [False,True]:
                x=np.column_stack((h,p,np.ones(len(p)),v)) if offset else np.column_stack((h,p,v))
                for dropped in range(int(groups.max())+1):
                    keep=groups!=dropped
                    b,_,rank,sv=np.linalg.lstsq(x[keep],y[keep],rcond=None)
                    amp=1000*np.linalg.norm(b[-4:].reshape(2,2),2) if rank==x.shape[1] else np.nan
                    rows.append([period,col,offset,dropped,keep.sum(),corr,rank,amp])
    return pd.DataFrame(rows,columns='days method offset omitted_group n R_full rank amplitude_uas'.split())

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv',type=Path)
    args=parser.parse_args()
    data=pd.read_csv(args.csv,dtype={'transit_id':str})
    if data.transit_id.duplicated().any() or not np.isfinite(data[['time','angle','parallax_factor_al','r','weighted']]).all().all():
        raise ValueError('Need unique transits with finite columns')
    out=analyze(data)
    print(out[out.omitted_group==0].to_string(index=False))
    out.to_csv(args.csv.with_name('sensitivity.csv'),index=False,mode='x')
