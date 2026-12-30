"""Build portable likelihood inputs from the sealed multi-host survey. Optional for replay."""
from pathlib import Path
import sys, json, csv, hashlib
import numpy as np
from scipy.linalg import block_diag
D=Path(__file__).resolve().parents[1]
SOURCE=D.parent/'multi-host'
sys.path.insert(0,str(SOURCE))
import final_wide as f
import reference as rr
from data import IN,load,read
def extract(k):
    known=k=='206893'
    if known:
        m=rr.make(load(IN/'audit/206893_qc.csv'),hip='nominal',rvs=True,al_floor=.035)
        x=np.array(json.loads(next(z['params'] for z in read(rr.OUT/'quality_scores.csv') if z['case']=='qc_all' and z['model']=='none')))
        im=m.base.g
        ti=im['mjd'];xy=m.base.xy.ravel()
        cams=np.array(['GRAVITY']*(len(im)-11)+rr.table('legacy.csv')['instrument'].tolist())
        wi=np.linalg.inv(m.W)
        ci=block_diag(*[w@w.T for w in wi]);keep=np.ones(len(xy),bool)
        bb=m.b
        tg=m.t[m.ia];s=m.s;c=m.c0;pf=m.pf;yg=m.gaia_obs;H=m.nuisance;Cg=m.cov
        tr=np.r_[m.base.s[:,0],m.t[m.iv]]
        yr=np.r_[m.base.s[:,1],1000*m.v['rv']]
        er=np.r_[m.base.s[:,2],1000*m.v['err']]
        inst=np.array(['HARPS']*m.nh+['Gaia']*len(m.v))
        jit={'HARPS':65.,'Gaia':375.}
        ma,sma,ref=1.29,.10,rr.REF
        pred=lambda y,h,P:m.predict(y,h,P)
        x0=x[:-1].copy();x[16]=0
        def predict(h,extra,P):
            dx,dy,r,u,w=pred(np.r_[x,extra],h,P)
            return np.c_[dx,dy].ravel(),u,np.r_[r,w]
        expected=next(float(z['chi0']) for z in read(rr.OUT/'quality_comparison.csv') if z['case']=='qc_all')
    else:
        if k in ('176535','112863','206505'):
            row=next(r for r in read(f.OUT/'sparse_wide.csv') if r['hd']==k)
            m=f.Model(k,hip='nominal',jitter=json.loads(row['jitter']))
            x=np.array(json.loads(row['parameters']))
        elif k=='4113':
            from hd4113 import control
            m=control()
            row=next(r for r in read(f.OUT/'4113_fit.csv') if r['case']=='known_Ab')
            full=np.array(json.loads(row['parameters']))
            x=full[:9]
            with open(D/'inputs'/'reference_4113.csv','w') as file:
                wr=csv.DictWriter(file,fieldnames=list(row));wr.writeheader();wr.writerow(row)
        else:m,x=f.wide_model(k)
        x0=x.copy()
        ti=m.ti;xy=m.xy;cams=m.im['camera'];keep=m.keep;ci=np.zeros((2*m.n,2*m.n))
        ci[np.ix_(keep,keep)]=m.Cim;ci[~keep,~keep]=1.
        bb=np.ones(m.n,bool)
        tg=m.tg;s=m.s;c=m.c;pf=m.pf;yg=m.yg;H=m.H;Cg=m.Cg
        tr=m.tr;yr=m.yr;er=m.rv['error'];inst=m.rv['inst'];jit=m.jitter
        ma,sma,ref=m.ma,m.sma,f.REF
        def predict(h,extra,P):
            return m.pred(np.r_[x,extra],h,P)
        expected=sum(m.residual(x)**2)
    # Tests of signs and scale against the previous independent Kepler solver.
    u=['','A','B','AB','AA'];probe=np.array([.234,1.15,.54,2.15,.12,2.35,.12,-1.])
    periods=[217.,95.6]
    order=np.lexsort((tr,inst))
    ins,ii=np.unique(inst[order],return_inverse=True)
    def pred0(h):
        a,b,c=predict(h,probe[:len(h)*4],periods[:len(h)])
        return np.r_[a,b,c[order]]
    check=np.array([pred0(h) for h in u])
    # Store differences to avoid repeating the same rows in the validation data.
    output=np.stack([check[0],check[1]-check[0],check[2]-check[0],check[3]-check[1]])
    ng=m.ng
    assert np.all(np.isfinite(xy[keep])) and keep[::2].all()
    assert np.all(np.diag(Cg)>0) and np.all(Cg[:ng,ng:]==0)
    assert np.allclose(Cg[:ng,:ng],np.diag(np.diag(Cg)[:ng]))
    if k not in ('42581','4113'):assert np.count_nonzero(ci)==sum(np.count_nonzero(ci[i:i+2,i:i+2]) for i in range(0,len(ci),2))
    else:assert np.all(keep) and np.max(abs(ci-ci.T))<1.e-7 and min(np.linalg.eigvalsh(ci))>0.
    assert len(set(m.g['transit_id']))==ng and len(tg)==ng+m.nhip
    j0=np.array([jit[i] for i in ins])
    # The J scale is an instrument-class scale. The new likelihood fits the noise.
    typical={'C07':5,'C14':5,'C98':10,'APF':4,'KECK1':6,'KECK2':5,'LICK13':12,'LICK6':12,'LICK8':12,
             'SOPHIE':12,'ELODIE':25,'HARPS':60,'HARPSpre':90,'HARPSpost':90,'HPF':40,'MCD':5,'MIKE':6,'PFS1':6,'PFS2':6,'Gaia':250}
    typical.update(SOPHIE1=10.,SOPHIE2=10.,UVES=5.,HIRES1=6.,HIRES2=5.)
    if k=='176535':typical.update(HARPSpre=4.)
    if k=='42581':typical.update(HARPSpost=4.,HARPSpre=4.)
    if k=='174429':typical.update(HARPSpost=600.,HARPSpre=600.,Gaia=1500.)
    jprior=np.array([typical[i] for i in ins],float)
    bundle=dict(hd=k,ref=ref,x0=x0,ma=ma,sma=sma,ti=ti,xy=xy,cams=cams,keep=keep,ci=ci,bb=bb,
        tg=tg,s=s,c=c,pf=pf,yg=yg,H=H,ng=ng,Cg=Cg,tr=tr[order],yr=yr[order],er=er[order],ins=ins,
        ii=ii,j0=j0,jprior=jprior,transits=m.g['transit_id'].astype(str),old_chi=expected)
    np.savez_compressed(D/'inputs'/f'{k}.npz',**bundle)
    np.savez_compressed(D/'validation'/f'{k}_old.npz',pred=output,probe=probe,periods=periods)
    return dict(HD=k,images_B=int(bb.sum()),images_c=int((~bb).sum()),image_coords=keep.sum(),
        Gaia=ng,Hip=m.nhip,RV_ground=sum(inst!='Gaia'),RV_Gaia=sum(inst=='Gaia'),instruments='|'.join(ins),old_chi2=expected,
        first_mjd=min(tg.min(),tr.min(),ti.min()),last_mjd=max(tg.max(),tr.max(),ti.max()),
        sha256=hashlib.sha256((D/'inputs'/f'{k}.npz').read_bytes()).hexdigest())
if __name__=='__main__':
    if '--extend' in sys.argv:
        k=sys.argv[-1]
        assert k in ('33632','19467','42581','174429','176535','112863','206505','4113')
        r=extract(k)
        with open(D/'inputs'/('inventory_'+k+'.csv'),'w') as f0:
            w=csv.DictWriter(f0,list(r));w.writeheader();w.writerow(r)
        print(r);sys.exit()
    if '--supplement' in sys.argv:
        r=extract('13724')
        with open(D/'inputs'/'inventory_supplement.csv','w') as f0:
            w=csv.DictWriter(f0,list(r));w.writeheader();w.writerow(r)
        print(r);sys.exit()
    rows=[]
    for k in ('206893','4747','984','182488','72946','190406'):
        rows.append(extract(k));print(rows[-1],flush=True)
    with open(D/'inputs'/'inventory.csv','w') as f0:
        w=csv.DictWriter(f0,rows[0].keys());w.writeheader();w.writerows(rows)

