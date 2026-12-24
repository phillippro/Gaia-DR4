"""Observation matrices for the revised HD 4113 posterior. All coordinates E,N in mas."""
from pathlib import Path
from functools import lru_cache
from copy import deepcopy
import sys,json,hashlib
import numpy as np
from scipy.linalg import block_diag
from epoch import ROOT,WORK,OUTPUT,CCD
POST=ROOT/'posterior'
sys.path.insert(0,str(POST))
from model import Model
from gravity import JD,XY,DATES,covariance,arrays
from orbit import REFERENCE
from joint import RHO,PA,SIG_R,SIG_T,IMAGE_JD

FITS=OUTPUT/'samples'
LIB=OUTPUT/'likelihood.so'
H2=['2016-07-20_0','2018-07-30_0','2018-07-31_0','2019-10-18_0']
K1='2017-08-14_0'
J3='2017-09-02_1'
K15='2015-10-08_0'
NORTH_ERR={2015:.25,2016:.052,2017:.069,2018:.063,2019:.051}
# Case options modify one measurement assumption at a time.
OPTIONS={
 'main':{},
 'nightly':dict(rv='nightly'),
 'pre2022':dict(rv='pre2022'),
 'nosp':dict(sphere=[]),
 'nohip':dict(hip=False),
 'nogravity':dict(gravity=[]),
 'grav1':dict(gravity=[0]),'grav2':dict(gravity=[1]),
 'no2016':dict(sphere=H2[1:]),
 'old':dict(sphere=[],published=[0,1]),
 'old16':dict(sphere=H2[1:],published=[1]),
 'k1':dict(sphere=sorted(H2+[K1])),
 'kj':dict(sphere=sorted(H2+[K1,J3])),
 'early':dict(sphere=sorted(H2+[K1,J3,K15])),
 'no_floor':dict(gr_common=0.,gr_ind=0.),
 'gravity_wide':dict(gr_common=.30,gr_ind=.25),
 'north_wide':dict(pupil=1.),
 'imaging_wide':dict(factor=2.),
 'local':dict(frame='local'),
 'rawhip':dict(frame='raw'),
 'hip2':dict(hip_extra=2.),'hip5':dict(hip_extra=5.),
 'transit':dict(gaia='transit'),
 'thin':dict(gaia='thin'),
 'gate4':dict(gaia='gate4'),
 'period':dict(gaia='period'),
 'agis':dict(gaia='additional'),
 'robust':dict(gaia='weight'),
 'fixed30':dict(fixed=.030),'fixed60':dict(fixed=.060),
 'independent':dict(shared=False),
 'alone':dict(hip=False,sphere=[],gravity=[]),
 'no_old_imaging':dict(hip=False,sphere=[]),
 'nogravity_nohip':dict(hip=False,gravity=[]),
}
OPTIONS.update({'joint' if case=='main' else 'joint_'+case:dict(settings,fit_ccd=True)
                for case,settings in list(OPTIONS.items())
                if case not in ('independent','transit','agis')})
for key,base in [('gaia0','joint'),('gate4_gaia0','joint_gate4'),('fixed60_gaia0','joint_fixed60')]:
    OPTIONS['joint_'+key]=dict(OPTIONS[base],gaia_reflex=0.)
OPTIONS['joint_gp']=dict(OPTIONS['joint'],rv_gp=True)
for nu in (6,10):
    OPTIONS[f'joint_rvt{nu}']=dict(OPTIONS['joint'],rv_df=nu)
# The Letter uses the reduced H2 positions in the repository. The original "joint" case
# continues to read locally measured positions from work/sphere/science.
OPTIONS['joint_h2'] = dict(OPTIONS['joint'], letter_h2=True)
OPTIONS['joint_swap'] = dict(OPTIONS['joint_h2'], test2016_pa=41.3)

def get(name,method='base'):
    p=WORK/'sphere/science'/(name+'_'+method+'.json')
    return json.loads(p.read_text())

def relative(sphere=None,gravity=None,published=None,pupil=.11,gr_common=.10,gr_ind=.10,factor=1.,
             letter_h2=False,test2016_pa=None):
    if sphere is None:sphere=H2
    if letter_h2:
        if sphere != H2 or published:
            raise ValueError('The Letter uses exactly four H2 measurements')
        records=json.loads((ROOT.parent/'student/data/h2.json').read_text())
        if [r['night']+'_0' for r in records]!=H2 or any(r['band']!='H2' for r in records):
            raise ValueError('Check the H2 epochs, order and filters')
    if gravity is None:gravity=[0,1]
    labels=[];dates=[];values=[];blocks=[];modes=[]
    for j,key in enumerate(sphere):
        r=records[j] if letter_h2 else get(key)
        if r['n_edge'] or r['score']<5 or r['rank']>2:raise ValueError('inspect image '+key)
        center=1.6 if r['night'].startswith('2018') else 3.
        floor=1.5 # independent processing term in addition to measured injection scatter
        # Relative positions are raw peak estimates. The small recovered median
        # offsets are included as second moments, with no post-hoc peak shifts.
        xy=np.array(r['en_mas'])
        cov=np.array(r['cov_mas2'])+np.outer(r['bias_en_mas'],r['bias_en_mas'])
        labels.append(r['night']+' '+r['band']);dates.append(r['mjd']+2400000.5)
        values.append(xy);blocks.append(factor**2*(cov+np.eye(2)*(center**2+floor**2)))
        tangent=np.array([xy[1],-xy[0]])*np.pi/180
        yr=int(r['night'][:4])
        # Shared north offset per season, common pupil offset, common fractional
        # plate-scale error. Residual centroid errors are in the diagonal floor.
        modes.append(dict(pupil=factor*pupil*tangent,scale=factor*.02*xy/r['scale'],
                          **{'north_'+str(yr):factor*NORTH_ERR[yr]*tangent}))
    for i in published or ():
        c,s=np.cos(PA[i]),np.sin(PA[i])
        B=np.array([[s,c],[c,-s]])
        labels.append(['literature2015','literature2016'][i])
        dates.append(IMAGE_JD[i]);values.append(RHO[i]*B[:,0])
        blocks.append((B*np.array([SIG_R[i]**2,SIG_T[i]**2]))@B.T)
        modes.append({})
    for i in gravity:
        labels.append('GRAVITY'+str(i+1));dates.append(DATES[i]);values.append(XY[i])
        blocks.append(covariance()[i]+np.eye(2)*gr_ind**2)
        modes.append({'GR_E':[gr_common,0.],'GR_N':[0.,gr_common]})
    if not labels:return [],np.empty(0),np.empty((0,2)),np.empty((0,0))
    cov=block_diag(*blocks)
    for mode in sorted(set(k for q in modes for k in q)):
        b=np.concatenate([q.get(mode,[0.,0.]) for q in modes])
        cov+=np.outer(b,b)
    if test2016_pa is not None:
        # Counterfactual S changes the angle only. The original covariance
        # (including H2 calibration correlations) has already been built.
        if not letter_h2 or test2016_pa!=41.3:
            raise ValueError('The angle substitution is defined only for the Letter H2 set')
        angle=np.deg2rad(test2016_pa)
        values[0]=np.linalg.norm(values[0])*np.array([np.sin(angle),np.cos(angle)])
    return labels,np.array(dates),np.array(values),cov

@lru_cache(None)
def _arrays(frame):
    return arrays(frame)
@lru_cache(None)
def _ccd():
    return CCD()

def make(case='main',rv_input=None,base_arrays=None,**overrides):
    options=dict(OPTIONS[case]);options.update(overrides)
    fit_ccd=options.pop('fit_ccd',False)
    rv_gp=options.pop('rv_gp',False)
    rv_df=options.pop('rv_df',None)
    gaia_reflex=options.pop('gaia_reflex',1.)
    gaia=options.pop('gaia','ccd')
    fixed=options.pop('fixed',None)
    shared=options.pop('shared',True)
    frame=options.pop('frame','global');hip=options.pop('hip',True)
    if base_arrays is not None:
        rows,meta,d=base_arrays
    else:
        rows,meta,d=_arrays(frame) if rv_input is None else arrays(frame,rv_input=rv_input)
    meta=deepcopy(meta)
    use=rows[:,1]==0
    if hip:use|=(rows[:,1]==2)
    rows=rows[use]
    if rv_gp:
        velocities=rows[rows[:,1]==0]
        rows=np.vstack([velocities[np.argsort(velocities[:,0])],rows[rows[:,1]!=0]])
    mode=options.pop('rv','all')
    if mode!='all':
        selected=[]
        for j,key in enumerate(meta['n_rv']):
            block=rows[(rows[:,1]==0)&(rows[:,4]==j)]
            if mode=='nightly':
                nights=np.floor(block[:,0]).astype(int)
                grouped=[]
                for n in np.unique(nights):
                    same=block[nights==n]
                    w=same[:,3]**(-2)
                    item=same[0].copy()
                    item[0]=np.average(same[:,0],weights=w)
                    item[2]=np.average(same[:,2],weights=w)
                    item[3]=1/np.sqrt(w.sum())
                    grouped.append(item)
                block=np.asarray(grouped)
            elif mode=='pre2022':
                block=block[block[:,0]<2459580.5]
            else:raise ValueError(mode)
            selected.append(block)
            meta['n_rv'][key]=len(block)
        rows=np.vstack([*selected,rows[rows[:,1]!=0]])
        assert sum(meta['n_rv'].values())=={'nightly':179,'pre2022':203}[mode]
    width=options.pop('hip_extra',0.)
    sigma=np.array(meta['tie']['sigma'])
    sigma[:2]=np.hypot(sigma[:2],width)
    meta['tie']['sigma']=sigma.tolist()
    g=_ccd().rows(gaia,options.pop('seed',260124))
    if 'rare_uas' in options:
        assert gaia=='ccd'
        rare=float(options.pop('rare_uas'))
        assert rare>=0 and np.isfinite(rare)
        alternate=_ccd().gate[_ccd().good]!=4
        assert alternate.sum()==25 and len(alternate)==len(g)
        g[alternate,3]=np.hypot(g[alternate,3],.001*rare)
    if 'drop_transit' in options:
        assert gaia=='ccd'
        g=g[g[:,4]!=options.pop('drop_transit')]
    if 'drop_period' in options:
        assert gaia=='ccd'
        g=g[_ccd().period[_ccd().good]!=options.pop('drop_period')]
    rows=np.vstack([rows,g])
    labels,days,xy,cov=relative(**options)
    if labels:
        images=np.zeros((2*len(days),16))
        images[:,0]=np.repeat(days,2);images[:,1]=3.;images[:,2]=xy.ravel()
        images[:,3]=1.;images[:,4]=np.repeat(np.arange(len(days)),2)
        images[:,5:7]=np.tile(np.eye(2),(len(days),1))
        rows=np.vstack([rows,images])
    meta.pop('only',None);meta.pop('extra_floor_mas',None)
    meta.update(case=case,gaia=gaia,n_gaia=len(g),n_groups=len(np.unique(g[:,4])),hip=hip,
                n_hip=int(np.sum(rows[:,1]==2)),shared=shared,frame=frame,
                labels=labels,days=days.tolist(),xy=xy.tolist(),image_cov=cov.tolist(),
                options={**OPTIONS[case],**overrides},matrix_sha256=hashlib.sha256(rows.tobytes()+cov.tobytes()).hexdigest())
    return Model((rows,meta,d),state_jd=JD,library=LIB,gaia_reflex=gaia_reflex,image_covariance=cov if labels else None,
                 colour_sigma=.085e-3,fixed_gaia_mas=fixed,shared=shared,fit_ccd=fit_ccd,
                 variable_rv=rv_input is not None,rv_gp=rv_gp,rv_df=rv_df)

def fitted(case):
    """Reopen the exact data model for a stored chain, including variable RV inventories."""
    p=FITS/case/'config.json'
    if not p.exists():return make(case)
    sys.path.insert(0,str(ROOT/'coralie'))
    from sampling import getmod
    return getmod(json.loads(p.read_text()))

if __name__=='__main__':
    labels,t,xy,cov=relative()
    for j in range(len(t)):
        v=xy[j];r=np.linalg.norm(v);a=np.rad2deg(np.arctan2(*v))
        B=np.array([v,[v[1],-v[0]]])/r
        C=cov[j*2:2*j+2,j*2:2*j+2]
        sr,st=np.sqrt(np.diag(B@C@B.T))
        print(labels[j],round(r,2),round(sr,2),round(a,3),round(st/r*180/np.pi,3))
    m=make()
    with np.load(WORK/'dynamics/nosp/production0.npz') as data:
        v,e=m(data['p'][:50].reshape(-1,24),True)
    print(m.rows.shape,'range',np.percentile(v,[0,50,100]),'base precision',m.sd)
