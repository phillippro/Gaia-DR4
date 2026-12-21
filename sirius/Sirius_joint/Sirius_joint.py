"""Sirius AB student pilot. Python 3.10+, run in a new directory.
python -m pip install numpy scipy astropy requests htof
python Sirius_joint.py test
python Sirius_joint.py fetch
python Sirius_joint.py fit --hip-model five
python Sirius_joint.py hst
Use --hip-model five ONLY for residuals against a five-parameter model.
For special solutions supply --hip-model restored and hip_reference_mas.txt
(one AL correction per accepted row: removed non-five-parameter motion
to ADD BACK, mas). Never assume the subtracted orbit is zero.
Raw A.vot, B.vot or hip/H032349.d may also be supplied manually.
Outputs: clean.csv, fit.json, scan.csv, completeness.csv. Use separate
directories for different runs. See --help. Test uses artificial data only.

Sources: Bond+2017 arXiv:1703.10625 Tables 2,4,6 (WFC3 averages);
Gaia arXiv:2612.03619; https://gaia.aip.de/metadata/gaiadr4/
Pilot assumptions: fixed AB period; independent Gaia origins and Hip
position/motion (no absolute Hip-Gaia baseline), shared Gaia PM and parallax,
fixed stellar mass for conversion; no LTT, perspective, chromatic or
bright-star calibration. Check residuals and scan-angle systematics before
scientific use. Recovery uses local orbit linearization, NOT a posterior.
"""
import argparse, json, io, pathlib, warnings
import numpy as np
from numpy import sin,cos,pi
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.table import Table
from astropy.coordinates import SkyCoord
P=pathlib.Path
B=2947050466531873024
HIP=32349
t,r,s,p,h=np.loadtxt(io.StringIO("""1997.2137 3.6811  0.0040 191.864  0.065
1997.3782 3.7229  0.0047 188.996  0.076
2001.8209 5.1909  0.0042 132.600  0.049
2002.3562 5.4271  0.0042 128.119  0.047
2002.8012 5.6285  0.0041 124.654  0.044
2003.2942 5.8598  0.0043 121.202  0.044
2003.7879 6.0894  0.0041 117.913  0.041
2004.6224 6.4675  0.0040 113.025  0.038
2005.3012 6.7901  0.0042 109.353  0.037
2006.0415 7.1261  0.0041 105.823  0.034
2006.9883 7.5551  0.0041 101.725  0.033
2008.0072 7.9858  0.0041 97.585  0.031
2010.6697 9.0224  0.0029 88.952  0.019
2011.7484 9.3956  0.0029 85.938  0.018
2012.7392 9.7128  0.0031 83.387  0.019
2014.2455 10.1454  0.0028 79.850  0.016
2016.6361 10.6983  0.0028 74.645  0.016""")).T
t=Time(t,format='byear').jyear
p=np.radians(p)
# Columns year, east and north projection, parallax factor, measurement, sigma.
H=np.vstack([np.c_[t,sin(p),cos(p),t*0,r*1000,s*1000],
             np.c_[t,cos(p),-sin(p),t*0,t*0,r*1000*np.radians(h)]])
def hip(opt):
    from htof.parse import HipparcosRereductionJavaTool
    P('hip').mkdir(exist_ok=True)
    d=HipparcosRereductionJavaTool()
    directory=str(P('hip').resolve())
    if not list(P('hip').rglob('*32349*')) and hasattr(d,'download_and_save'):
        d.download_and_save('32349',directory)
    d.parse('32349',directory)
    solution=str(d.meta.get('catalog_soltype','unknown'))
    if opt.mode=='fit' and opt.hip_model=='five' and solution not in ('5','5.0','unknown','None'):
        raise ValueError('HIP special solution '+solution+'; restore removed motion first')
    print('Hip metadata:',str(d.meta)[:900])
    a=np.asarray(d.scan_angle).ravel()
    x=np.column_stack([Time(np.array(d.julian_day_epoch()).ravel(),format='jd').jyear,
        sin(a),cos(a),np.asarray(d.parallax_factors).ravel(),
        np.asarray(d.residuals).ravel(),np.asarray(d.along_scan_errs).ravel()])
    x=x[np.isfinite(x).all(1)&(x[:,5]>0)]
    if len(x)<6 or not np.all((x[:,0]>1989)&(x[:,0]<1994)): raise ValueError('Check HIP epochs')
    np.savetxt('hip_checked.txt',x,header='year east north pf residual_mas sigma_mas')
    return x
def readtab(path):
    u=Table.read(path,format='votable')
    u.rename_columns(u.colnames,[x.lower() for x in u.colnames])
    if not len(u) or 'centroid_pos_al' not in u.colnames: raise ValueError('Empty/invalid TAP response')
    return u
def fetch(k):
    import requests
    path=P(k+'.vot')
    if path.exists(): return readtab(path)
    query='SELECT * FROM gaiadr4.'+('bright_source_epoch_astrometry' if k=='A' else 'epoch_astrometry WHERE source_id='+str(B))
    print(query)
    for url in ['https://gaia.aip.de/tap/sync','https://gea.esac.esa.int/tap-server/tap/sync']:
        try:
            res=requests.post(url,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',QUERY=query,MAXREC=100000),timeout=(15,180))
            res.raise_for_status()
            if b'OVERFLOW' in res.content.upper(): raise ValueError('truncated')
            tmp=P(k+'.part');tmp.write_bytes(res.content)
            tab=readtab(tmp);tmp.replace(path);return tab
        except Exception as e: print(url,e)
    raise RuntimeError('Export the printed query as VOTable to '+str(path))
def gaia(u,k,opt):
    sky=SkyCoord(u['ra0'].astype(float).value,u['dec0'].astype(float).value,unit='deg')
    sep=sky.separation(SkyCoord(101.287,-16.716,unit='deg')).arcsec
    ids=np.array(u['source_id'],dtype=np.int64)
    sel=(sep<90) if k=='A' else (ids==B)&(sep<90)
    if len(np.unique(ids[sel]))!=1 or (k=='A' and B in ids[sel]): raise ValueError('Check Sirius crossmatch')
    print(k,ids[sel][0],sel.sum(),'raw transits')
    out=[];seen=set()
    for row in u[sel]:
        if row['transit_id'] in seen: raise ValueError('duplicate transit')
        seen.add(row['transit_id'])
        if any(bool(row[n]) for n in ['blended','multipeak']):continue
        def arr(n):return np.atleast_1d(np.ma.asarray(row[n],dtype=float).filled(np.nan))
        dt,ang,pf,val,err=np.broadcast_arrays(arr('obs_time_tcb')+arr('obs_time_bary_corr'),arr('scan_pos_angle'),arr('parallax_factor_al'),arr('centroid_pos_al'),arr('centroid_pos_error_al'))
        ok=np.isfinite(dt+ang+pf+val+err)&(err>0)&(abs(pf)<1.1)
        if opt.agis:ok &= arr('used_by_agis_al')==1
        if not ok.any():continue
        w=err[ok]**-2
        avg=lambda z:np.average(z[ok],weights=w)
        yr=opt.origin+avg(dt)/(86400e9*365.25)
        if not 2014.5<yr<2020.5:raise ValueError('Check ns epoch and --origin, got '+str(yr))
        if yr<2014.775:continue
        a=np.radians(ang)
        out.append([yr,avg(sin(a)),avg(cos(a)),avg(pf),avg(val)-avg(pf)*getattr(opt,'bias'+k),
                    np.hypot(w.sum()**-.5,getattr(opt,'floor'+k))])
    if len(out)<4:raise ValueError(k+' insufficient clean transits; inspect flags')
    return np.array(out)
def orbit(z,T):
    a,i,o,T0,e,w=z[:6];i,o,w=np.radians([i,o,w])
    M=2*pi*(T-T0)/50.1284;E=M.copy()
    for _ in range(12):E-=(E-e*sin(E)-M)/(1-e*cos(E))
    X,Y=cos(E)-e,np.sqrt(1-e**2)*sin(E)
    U,V=X*cos(w)-Y*sin(w),cos(i)*(X*sin(w)+Y*cos(w))
    return a*np.array([U*sin(o)+V*cos(o),U*cos(o)-V*sin(o)])
def run(data,opt):
    full=len(data)>1
    labels=np.concatenate([np.repeat(k,len(v)) for k,v in data.items()])
    T,x,y,pf,m,sig=np.vstack(list(data.values())).T
    if not np.isfinite([T,x,y,pf,m,sig]).all() or min(sig)<=0:raise ValueError('nonfinite data')
    A,D,L=[labels==k for k in ['A','B','HIP']]
    g=A|D;rel=labels=='HST';target=D|rel
    names='a_mas i_deg node_deg Tperi_Jyr e omega_deg'.split()
    z0=[7495.7,136.336,45.4,Time(1994.5715,format='byear').jyear,.59142,149.161]
    lo=[7000,120,20,1993,.5,130];hi=[8000,150,70,1996,.7,170]
    if full:
        names+=['MB_over_total','plx','GpmE','GpmN','Ae','An','Be','Bn','He','Hn','HpmE','HpmN']
        z0+=[.3304,379,-550,-1220]+[0.]*8
        lo+=[.2,350]+[-1e5]*10;hi+=[.45,410]+[1e5]*10
    def model(z):
        e,n=orbit(z,T);ab=x*e+y*n
        if not full:return ab
        q,pl,me,mn,ae,an,be,bn,he,hn,hm,hnm=z[6:]
        return (rel+D*1.-q*(g|L))*ab+pf*pl+g*(T-2017.5)*(x*me+y*mn)+A*(x*ae+y*an)+D*(x*be+y*bn)+L*(x*he+y*hn+(T-1991.25)*(x*hm+y*hnm))
    if opt.mode=='test':
        rng=np.random.default_rng(42);m=model(z0)+rng.normal(size=len(T))*sig
    fit=least_squares(lambda z:(m-model(z))/sig,z0,bounds=(lo,hi),x_scale='jac',max_nfev=1500)
    if not fit.success or np.linalg.matrix_rank(fit.jac)<len(z0):raise RuntimeError('fit failed or singular')
    if opt.mode=='test':assert abs(fit.x[7]-379)<2
    R=np.eye(len(T))-fit.jac@np.linalg.pinv(fit.jac)
    res=fit.fun;report=dict(zip(names,fit.x.tolist()))
    report.update(mode=opt.mode,options=vars(opt),chi2=float(res@res),dof=len(T)-len(z0),bounds=fit.active_mask.tolist())
    for k in data:
        j=labels==k
        report[k]=dict(n=int(sum(j)),rms_mas=float(np.mean((sig[j]*res[j])**2)**.5),normalized_rms=float(np.mean(res[j]**2)**.5))
    print(report)
    out=P(opt.mode+'_results');out.mkdir(exist_ok=True)
    with (out/'clean.csv').open('w') as fh:
        print('source,Jyr,east,north,pf,value_mas,sigma_mas,residual_mas',file=fh)
        for row in zip(labels,T,x,y,pf,m,sig,res*sig):print(*row,sep=',',file=fh)
    (out/'fit.json').write_text(json.dumps(report,indent=2))
    if any(fit.active_mask) or report['chi2']/report['dof']>10:raise RuntimeError('Do not interpret: inspect model, reference orbit, units and outliers')
    # Blind circular search after projecting out local binary and frame parameters.
    f=np.linspace(.6,12,1501);rng=np.random.default_rng(313)
    def basis(freq):
        a=2*pi*freq*(T-2017.5)
        return np.c_[x*cos(a),x*sin(a),y*cos(a),y*sin(a)]*(target/sig)[:,None]
    Q=np.array([np.linalg.qr(R@basis(v))[0].T for v in f])
    def power(b):return ((Q.reshape(-1,len(T))@b).reshape(len(f),4,-1)**2).sum(1)
    d=power(res).ravel();scale=max(1,np.sqrt(res@res/report['dof']))
    null=np.concatenate([power(rng.normal(size=(len(T),50))*scale).max(0) for _ in range(opt.null//50)])
    cut=np.quantile(null,.99)
    report.update(peak_days=365.25/f[d.argmax()],FAP=(1+int(sum(null>=d.max())))/(1+len(null)),threshold=float(cut),noise_scale=float(scale))
    (out/'fit.json').write_text(json.dumps(report,indent=2))
    print('peak, global FAP',report['peak_days'],report['FAP'])
    np.savetxt(out/'scan.csv',np.c_[365.25/f,d],delimiter=',',header='days,delta_chi2')
    N=opt.trials;pl=report.get('plx',379.21)
    with (out/'completeness.csv').open('w') as fh:
        print('period_d,mass_Mj,alpha_mas,n,recovered,fraction,mc_se',file=fh)
        for period in [40,59.41,100,180,300,365.25,500]:
            freq=365.25/period
            u,v=rng.uniform(0,2*pi,(2,N));ci=rng.uniform(-1,1,N)
            C=np.array([cos(u)*cos(v)-sin(u)*sin(v)*ci,-cos(u)*sin(v)-sin(u)*cos(v)*ci,sin(u)*cos(v)+cos(u)*sin(v)*ci,-sin(u)*sin(v)+cos(u)*cos(v)*ci])
            # Fixed observed noise realization; evaluate all trial masses by quadratic expansion.
            G=(Q.reshape(-1,len(T))@basis(freq)).reshape(len(f),4,4)
            base=(Q@res)
            masses=np.geomspace(.05,200,38);counts=np.zeros(len(masses),int)
            mp=masses*.0009546;total=1.018+mp
            amps=pl*mp/total*(total/freq**2)**(1/3)
            for j in range(0,N,64):
                unit=G@C[:,j:j+64];sq=(unit**2).sum(1);cross=2*(unit*base[:,:,None]).sum(1)
                for l,amp in enumerate(amps):
                    score=d[:,None]+amp*(cross+amp*sq);idx=score.argmax(0)
                    counts[l]+=sum((score.max(0)>cut)&(abs(f[idx]-freq)<.5/np.ptp(T[target])))
            for mass,amp,num in zip(masses,amps,counts):
                frac=num/N;print(period,mass,amp,N,num,frac,np.sqrt(frac*(1-frac)/N),sep=',',file=fh)
            ok=np.minimum.accumulate((counts/N)[::-1])[::-1]>=.95
            print(period,'days; M95 grid (Mj)',masses[ok][0] if ok.any() else 'not reached')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode',choices=['fetch','fit','test','hst'])
    ap.add_argument('--hip-model',choices=['five','restored'])
    ap.add_argument('--agis',action='store_true',help='require used_by_agis_al')
    for key,val in dict(origin=2010.,floorA=1.,floorB=.2,biasA=0.,biasB=0.,hipplx=379.21).items():
        ap.add_argument('--'+key,type=float,default=val,help='Julian year for origin; otherwise mas, verify before use')
    ap.add_argument('--null',type=int,default=5000);ap.add_argument('--trials',type=int,default=1000)
    opt=ap.parse_args()
    if opt.null<100 or opt.trials<1:ap.error('increase null/trials')
    data={'HST':H}
    if opt.mode=='test':
        rng=np.random.default_rng(7)
        for k,start,end,count,err in [('HIP',1990,1993,55,2),('A',2018,2020,12,1),('B',2015,2020,45,.3)]:
            a=rng.uniform(-pi,pi,count);tt=rng.uniform(start,end,count)
            data[k]=np.c_[tt,sin(a),cos(a),sin(a)*cos(2*pi*tt)+.6*cos(a)*sin(2*pi*tt),tt*0,tt*0+err]
    if opt.mode in ('fetch','fit'):
        failures=[]
        for key in ['A','B','HIP']:
            try:data[key]=hip(opt) if key=='HIP' else gaia(fetch(key),key,opt)
            except Exception as ex:failures.append((key,repr(ex)))
        if failures:raise SystemExit(str(failures))
        if opt.mode=='fetch':raise SystemExit('Inspect HIP reference solution before fit')
        if not opt.hip_model:ap.error('Confirm Hip reference model. See --help')
        z=data['HIP'];z[:,4]+=z[:,3]*opt.hipplx
        if opt.hip_model=='restored':
            correction=np.loadtxt('hip_reference_mas.txt')
            if correction.shape!=(len(z),):raise ValueError('HIP correction size')
            z[:,4]+=correction
    run(data,opt)
