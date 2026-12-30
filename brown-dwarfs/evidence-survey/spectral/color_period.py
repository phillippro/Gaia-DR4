"""Test for spectral differences without conditioning on the 171 d waveform.
Separate controls ask whether annual or calibration covariates absorb
a signed projection at the previously published time and phase.
"""
import numpy as np,sys
import color_motion as cm
import profile_period as pp
import clock_fit as cl
from scipy.stats import norm,t as student,chi2
bg=cm.bg
OUT=cm.OUT/'times'
options=[('base',1),('base',2),('base',3),('fit',1),('observer',1),('tight',1),('more',1),('earth',1),
         ('independent',1),('short',1),('long',1),('cut',1),('exclude2',1)]
def data(name,key):
    if name=='base':
        z=dict(np.load(cm.OUT/'reference.npz'));g=z['t'];T=z['T'];Q=z['Q'];y=z['y'];V=z['C']
    else:
        z=np.load(cm.OUT/'refit'/f'fit_{name}.npz');g=z['time'];T=z['T'];Q=z['Q']
        y=z['raw']*1.e3;V=z['rawC']*1.e6
    n=len(Q);j=slice(key*n,(key+1)*n)
    d=[bg.read(cm.co.D/'epochs.csv')[i]for i in T]
    t=g-np.mean(g);W=y[j];C=V[j,j]
    return t,Q,W,C,T,bg.col(d,'season'),bg.col(d,'BERV'),g,d
def conditions(t,g,d):
    b=bg.col(d,'BERV')
    s=bg.col(d,'season')
    e=2.*np.pi*t/365.25
    def harmonic(e):return [np.sin(e),np.cos(e)]
    air,water,shift,width,lines,snr,slope=[bg.col(d,k)for k in ('airmass','water','wave_shift','width','line_rms','snr','wave_slope')]
    year=harmonic(e);season=[1.*(s==2),1.*(s==3)]
    yield 'constant',[]
    yield 'time',[t]
    yield 'season',season
    yield 'year',year
    yield 'annual_harmonics',year+harmonic(2.*e)
    yield 'half_year',harmonic(2.*e)
    yield 'BERV',[b]
    yield 'BERV2',[b,b*b]
    yield 'BERV3',[b,b*b,b*b*b]
    yield 'season_BERV',season+[b]
    yield 'water',[water]
    yield 'BERV_water',[b,water,water*b]
    yield 'precision',[snr,air,water]
    yield 'calibration',[shift,width,lines,slope]
    yield 'all',[snr,air,water,shift,width,lines,slope,b]
    yield 'all_seasons',[snr,air,water,shift,width,lines,slope,b]+season
def controls(key):
    t,Q,y,C,T,season,berv,g,d=data(*key)
    wave=cl.template(g)[:,0]
    rows=[]
    for kind in ['measurement','independent','red','BERV','year']:
        if kind=='measurement':N=C;sd=h=0.
        else:
            _,h,sd,V=pp.smooth(t,berv,Q,y*.001,C*1.e-6,kind)
            N=V*1.e6
        B=np.linalg.solve(np.linalg.cholesky(N),np.eye(len(y)))
        w=B@y;G=B@Q;x=G@wave
        for label,cols in conditions(t,g,d):
            P=np.eye(len(y))
            if cols:
                X=G@np.array(cols).T
                assert np.linalg.matrix_rank(X)==len(cols)
                U=np.linalg.qr(X,mode='reduced')[0]
                P-=U@U.T
            denom=x@P@x
            m=x@P@w/denom;se=np.sqrt(1./denom)
            chi=(w-m*x)@P@(w-m*x)
            df=len(y)-1-len(cols);scale=np.sqrt(chi/df)
            X=np.array([wave]+cols).T
            beta=np.linalg.lstsq(G@X,w,rcond=None)[0]
            assert abs(beta[0]-m)<1.e-6
            rows.append(dict(name=key[0],variable=cm.KEYS[key[1]],noise=kind,amp=sd*1.e3,scale=h,trend=label,
                  rank=len(cols),information=denom/(x@x),signed=m,sd=se,z=m/se,p=2.*norm.sf(abs(m)/se),
                  chi=chi,dof=df,scale_factor=scale,two_sided=student.sf(abs(m)/se/scale,df)*2.,
                  gain=(m/se)**2,total=w@w,reduced=chi/df))
    return rows
def run(j,n):
    OUT.mkdir(exist_ok=True,parents=True)
    name,i=options[j]
    x=data(name,i)
    # Use km/s in the smoothing kernel to preserve its bounds.
    t,Q,y,C,T,season,berv=x[:7]
    a,b,c=pp.scan(t,Q,y*.001,C*1.e-6,T,season,berv,197781+j,m=n)
    for r in a+b+c:r.update(name=name,variable=cm.KEYS[i])
    v=controls(options[j])
    base=v[0]
    z=cm.OUT/'refit'/f'motion_{name}.csv'
    if z.is_file():
        old=bg.read(z)[0]
        assert abs(float(old['temperature_free'])-base['signed'])<1.e-7
        assert abs(float(old['temperature_free_sd'])-base['sd'])<1.e-7
    key='%02d'%j
    for k,r in [('peaks',a),('power',b),('laws',c),('controls',v)]:
        bg.save(OUT/f'{k}_{key}.csv',r)
    print(j,name,i,base['signed'],base['sd'],a[0]['period'],a[0]['p_independent'],a[0]['p_red'],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))

