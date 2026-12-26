"""Spectroscopic control from Gray (2016), ApJ 832, 68, Sec. 3 and Table 2.
The timing comes from spectroscopy. Neither the velocity amplitude nor omega
is used in any sky fit. This is not a fit to individual spectra.
"""
from paths import out,save,Y,EPOCH
from kepler import pal,ks,sky
import astrometry as ast
import numpy as np

SID='1297565458994346240'
P0,ERR=411.04,.04
ECC,T=0.5613,2453315.12
KRV,WRV=13.05,21.9

def infer(q,P,plx):
    """Read a, i and omega (mod 180 deg) from the projected ellipse."""
    S=q.reshape(2,2)
    u,d,vt=np.linalg.svd(S)
    w=np.degrees(np.arctan2(-u[1,0],u[0,0]))%180.
    inc=np.degrees(np.arccos(np.clip(-np.linalg.det(S)/d[0]**2,-1.,1.)))
    axis=d[0]*.001
    h=np.deg2rad(w)
    l=(np.cos(h)*S[0]-np.sin(h)*S[1])/d[0]
    node=np.degrees(np.arctan2(l[0],l[1]))%360.
    np.testing.assert_allclose(d[0]*sky(*np.deg2rad([inc,node,w])),q,atol=1.e-6)
    return np.r_[axis,inc,w,node,ks(P,ECC,axis,plx,inc)*.001]

def regression(B,y,train):
    b,_,rank,_=np.linalg.lstsq(B[train],y[train],rcond=None)
    assert rank==B.shape[1]
    return b,y-B@b

def run():
    target,=out('oa_elements').query("HIP==80816").itertuples()
    assert target.source_id==SID
    s=ast.load_star(SID,80816,refresh=True)
    groups=np.unique(s.g)
    assert len(s.g)==50 and len(groups)==30
    prediction=out('magnitude_orbits').query("source_id==@SID and k==21 and sample=='family'").set_index('method')
    rows=[];points=[]
    for P in (P0,P0-ERR,P0+ERR):
        times=s.a.year_offset.values*Y
        A=pal(times,s.X,P,ECC,T-EPOCH)
        for j,method in enumerate(['median','weighted']):
            field=prediction.loc[method,'prediction']
            for key,corr in [('raw',0.),('field',field),('free',0.)]:
                X=np.c_[s.X,np.ones(len(s.g))] if key=='free' else s.X
                full=np.c_[X,A]
                keep=np.ones(len(X),dtype=bool)
                base,y=regression(X,s.y[:,j]-corr,keep)
                fit,res=regression(full,s.y[:,j]-corr,keep)
                if key=='raw':par0=fit[4]
                change=(fit[4]-par0)/1000.
                v=infer(fit[-4:],P,target.plx)
                offset=fit[5] if key=='free' else corr
                estimate=np.r_[v,offset]
                jack=[];cv=np.empty((len(X),2))
                for k,g in enumerate(groups):
                    train=s.g!=g
                    f=s.fold[k,:,j]-corr
                    b,r=regression(full,f,train)
                    e=regression(X,f,train)[1]
                    cv[~train]=np.c_[e[~train],r[~train]]
                    jack.append(np.r_[infer(b[-4:],P,target.plx),b[5] if key=='free' else corr])
                z=np.asarray(jack)
                for col,cycle in [(2,180.),(3,360.)]:
                    z[:,col]=estimate[col]+(z[:,col]-estimate[col]+cycle/2.)%cycle-cycle/2.
                se=np.sqrt((len(z)-1.)*np.mean((z-z.mean(axis=0))**2,axis=0))
                rms,rms_orb=np.sqrt(np.mean(cv**2,axis=0))
                row=dict(source_id=SID,P=P,e=ECC,periastron=T,reference_K_kms=KRV,reference_omega_deg=WRV,
                         method=method,model=key,n=len(X),groups=len(groups),plx_mas=target.plx,
                         delta_plx_mas=change,K_shifted_kms=v[-1]*target.plx/(target.plx+change),
                         cv0_uas=rms,cv_orbit_uas=rms_orb,gain_uas=rms-rms_orb,
                         least_K_kms=z[:,4].min(),most_K_kms=z[:,4].max())
                for col,x,a in zip(['axis_mas','inc_deg','omega_deg','node_deg','K_kms','offset_uas'],estimate,se):
                    row[col]=x
                    if col!='offset_uas' or key=='free':row['jk_'+col]=a
                for col,x in zip('BAGF',fit[-4:]):row[col+'_uas']=x
                rows.append(row)
                if P==P0:
                    for l,t in enumerate(times):
                        points.append(dict(source_id=SID,transit_id=s.a.transit_id.iloc[l],group=s.g[l],
                              method=method,model=key,jd=t+EPOCH,phase=((t+EPOCH-T)/P)%1.,
                              al_uas=y[l],orbit_uas=y[l]-res[l],res_uas=res[l],
                              cv0_uas=cv[l,0],cv_orbit_uas=cv[l,1]))
    save('beta_her_points',points,17)
    t=save('beta_her_fits',rows,16)
    print(t[t.P==P0][['method','model','axis_mas','inc_deg','omega_deg','K_kms','jk_K_kms','offset_uas',
          'jk_offset_uas','cv0_uas','cv_orbit_uas','gain_uas']].round(4).to_string(index=False))

if __name__=='__main__':run()
