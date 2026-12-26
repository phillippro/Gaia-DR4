"""Allow every partial signed offset when requiring a common improvement.

For a fixed orbit, unnormalised Gaia mean squared excess is quadratic in the
offset fraction. Interpolate with a uniform second derivative allowance. This
retrospective sensitivity calculation uses no estimated shrinkage fraction.
"""
from envelope import *
from common import loss_mesh
from hipparcos import records,weighted

def main():
    d,c=get()
    a=590.
    steps=np.linspace(0.,1.,21)
    L0,L1=operator(d,'base'),operator(d,'freeAL')
    bound=read('ccd_bound').set_index('nuisance')
    pixel=a*max(bound.loc[x,'rms_per_uas'] for x in ('base','freeAL'))
    # ||(L1-L0)t|| / sqrt(n), uniform over all orbit angles and periods.
    delta=a*np.linalg.norm(L1-L0,2)*rms(np.hypot(d.east,d.north))
    times={'EPOCH':records(),'BJD':records(bjd=True)}
    h={z:weighted(f,'group') for z,f in times.items()}
    rows=[];geo={}
    for tag in TAGS:
        y=d[tag+'_held'].values
        dr=d[tag+'_freeAL_held'].values-y
        norm=max(rms(y)**2,rms(y+dr)**2)
        pad=np.max(np.diff(steps))**2/4*(delta**2+2*rms(dr)*delta)
        geo[tag]=(y,dr,norm,pad)
    for K in (5.,10.):
        for left,right in zip((3736,3794,3852,3910),(3794,3852,3910,3968)):
            grid=np.arange(2*left,2*right+1)/20.
            for s in (-1,1):
                hl={}
                for time,f in times.items():
                    mat,r,_=h[time]
                    g=Geometry(f,'base',grid,custom=mat)
                    hl[time]=loss_mesh(g,r,s,a,K,1024)[0]
                # Cells with positive Hipparcos lower bound are already settled.
                living={t:v<=0. for t,v in hl.items() if (v<=0.).any()}
                if not living:continue
                best={}
                for lam in steps:
                    g=Geometry(d,'base',grid,custom=L0+lam*(L1-L0))
                    for tag,(y,dr,norm,pad) in geo.items():
                        v=y+lam*dr
                        low=loss_mesh(g,v,s,a,K,1024)[0]*rms(v)**2
                        for time,mask in living.items():
                            u=low[mask].min()
                            j=tag,time
                            if j not in best or u<best[j][0]:best[j]=u,lam
                for (tag,time),(lo,at) in best.items():
                    y,dr,norm,pad=geo[tag]
                    v=lo-pad
                    # For v>0 the smallest RMS gain over all baseline errors
                    # bounded by sqrt(norm) is at the largest baseline.
                    guard=(np.sqrt(norm+v)-np.sqrt(norm)) if v>0 else np.nan
                    rows.append(dict(method=tag,time=time,K_limit=K,first=grid[0],last=grid[-1],sense=s,
                        possible_cells=living[time].sum(),at_grid_fraction=at,excess_low_sq=v,
                        interpolation_pad_sq=pad,null_upper_sq=norm,positive_lower_uas=guard,
                        ccd_allowance=pixel,ccd_lower_uas=guard-pixel))
        print('Offset continuum K',K,flush=True)
    t=pd.DataFrame(rows)
    assert len(t)>0
    save('offset_range',t)
    print(t.groupby(['method','time','K_limit']).agg(cells=('possible_cells','sum'),
       lower_mse=('excess_low_sq','min'),visit_bound=('positive_lower_uas','min'),
       ccd_bound=('ccd_lower_uas','min')).round(5).to_string())
if __name__=='__main__':main()
