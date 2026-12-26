"""Allow the long-term quadratic drift fitted by Borgniet et al. (2014).

Post hoc control. Check the individual spectra and the nightly series. The
published solution used SOPHIE and SOPHIE+ as separate samples. A slow trend
and a second companion cannot be distinguished here.
"""
from joint import *
from rv_orbits import search
from rephase import freeorbit
from spectra import viz

def make_block(r,observations,weight,degree):
    if observations=='exposure':
        v=viz('rv113337')
        d=pd.DataFrame(dict(t=v.BJD+2454000.,rv=1.e3*v.RV,sigma=1.e3*v.e_RV,era=np.where(v.Flag==0,'SOPHIE','SOPHIE+')))
    else:
        d,_=veldata(r)
    X=vel.nuis(d)
    dt=(d.t.values-d.t.mean())/Y
    if degree:X=np.c_[X,dt]
    if degree>1:X=np.c_[X,dt**2]
    A=velmat(d.t.values,r.P,r.e,r.t0)
    F=np.c_[X,A]
    err=vel.residual(F,d.rv.values)
    sd=max(np.linalg.norm(err)/np.sqrt(len(err)-F.shape[1]),d.sigma.median())
    w={'formal':d.sigma.values,'equal':np.full(len(d),sd),'jitter':np.hypot(d.sigma.values,20.)}[weight]
    return Block('V',d.t.values-EPOCH,d.rv.values,X,w,np.floor(d.t.values),r.plx,era=d.era.values)
def main():
    r=labels()['HD 113337']
    tab=[];models=[];ts=[]
    for obs,weight,deg in [('exposure','formal',2),('exposure','jitter',2),('exposure','equal',2),
                          ('night','equal',0),('night','equal',1),('night','equal',2)]:
        v=make_block(r,obs,weight,deg)
        w,_=search([v],260.,390.,.85,r)
        x=v.clean(unit_rv(v.t+EPOCH,r))
        vv=x@x
        B=x@v.u/vv
        spec=dict(times=obs,weight=weight,order=deg,nom_B=B,nom_se=vv**-.5,**w)
        tab.append(spec)
        print(obs,weight,deg,np.round([w['P'],w['e'],w['K'],w['V_rms'],B],3))
    for include in [False,True]:
        blocks=prepare(r,0,'raw','both' if include else 'base')
        blocks[2]=make_block(r,'night','equal',2)
        fixed,_=fixedorbit(r,blocks)
        par,t=freeorbit(r,blocks,'wide',validate=True)
        key=''.join(a.key for a in blocks)
        print(key,[round(par[k],3) for k in ['P','e','K','inc','alpha_mas']])
        models.append(dict(blocks=key,**par,at_P_K=fixed['K'],at_P_i=fixed['inc'],at_P_a=fixed['alpha_mas']))
        ts.append(t.assign(blocks=key))
    save('sophie_check',tab,16)
    save('sophie_joint',models,16)
    save('sophie_points',pd.concat(ts,ignore_index=True),16)
if __name__=='__main__':main()
