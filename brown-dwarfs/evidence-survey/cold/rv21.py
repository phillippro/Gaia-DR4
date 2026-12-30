"""Extract the HIP 66074 velocities. BJD_UTC printed by Sozzetti et al.
Convert that time column, retaining full input precision and offsets.
"""
from select_list import P,S,D,save
import numpy as np
import re,sys,subprocess,hashlib
from pathlib import Path
from astropy.time import Time
K=S.parents[3]/'dwarfs'/'data'/'combined'/'HIP66074'
I=P/'input'
def readpdf(path):
    return subprocess.check_output(['pdftotext','-layout',path,'-']).decode().replace('−','-')
def run(h,n):
    lines=[];inputs=[]
    def add(f,origin,label):
        inputs.append(dict(file=f.name,origin=origin,label=label,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    add(h,'https://openaccess.inaf.it/bitstream/20.500.12386/34943/1/aa47329-23.pdf','Sozzetti et al. 2023 Table D.1, TERRA, doi:10.1051/0004-6361/202347329')
    add(n,'https://iopscience.iop.org/article/10.3847/1538-3881/aec132/pdf','Fitzmaurice et al. Table A1, SERVAL, doi:10.3847/1538-3881/aec132')
    hires=K/'HIP66074_KECK.vels';record=K/'HIP66074_activity_HIRES_Teklu2025.tsv'
    for f in (hires,record):add(f,'dwarfs/data/combined/HIP66074/'+f.name,'Keck HIRES, tabulated local correction')
    y=np.loadtxt(hires,skiprows=1,usecols=(0,1,2,3))
    assert len(y)==12 and (np.diff(y[:,0])>0).all()
    q=np.genfromtxt(record,skip_header=1,delimiter='\t',usecols=(0,7,8,9,10))
    te,r,s,c,sc=q.T
    np.testing.assert_allclose(te,y[:,0],rtol=0,atol=1.e-5)
    np.testing.assert_allclose(y[:,1],r-c,rtol=0,atol=.006)
    np.testing.assert_allclose(y[:,2],np.hypot(s,sc),rtol=0,atol=.006)
    for (jd,rv,e,S),u,w in zip(y,r,s):
        # Reproduce the 10-point selection used in the published joint RV
        # fit. Also check the last post-campaign and low-S/N points.
        used=abs(jd-2455042.76395)>.0001 and jd<2457000
        lines.append(dict(inst='HIRES',jd=jd,bjd_tdb=jd,scale='assumed TDB',rv=rv,err=e,index=S,index_err='',main=int(used),raw=u,raw_err=w))
    t=readpdf(h)
    assert 'BJDUTC' in t
    vr=re.findall(r'\s+(59\d{3}\.\d+|60\d{3}\.\d+)\s+([-0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s*$',t,re.M)
    assert len(vr)==60
    for jd,x,e,v,w in vr:
        u=2400000+float(jd)
        lines.append(dict(inst='HN',jd=u,bjd_tdb=Time(u,scale='utc',format='jd').tdb.jd,scale='UTC',rv=x,err=e,index=v,index_err=w,main=1,raw=x,raw_err=e))
    vr=re.findall(r'(2460\d+\.\d+)\s+([-0-9.]+)\s+([0-9.]+)\s+RUN([23])',readpdf(n))
    assert len(vr)==23
    for jd,x,e,a in vr:
        lines.append(dict(inst='NEID'+a,jd=jd,bjd_tdb=jd,scale='assumed TDB',rv=x,err=e,index='',index_err='',main=1,raw=x,raw_err=e))
    assert sum(r['main'] for r in lines)==93
    assert np.all(np.diff([float(r['bjd_tdb']) for r in lines])>0)
    assert min(float(r['err']) for r in lines)>.1
    save(I/'rv21.csv',lines);save(P/'rv21_sources.csv',inputs)
    print(len(lines),'raw',sum(r['main'] for r in lines),'included',min(float(r['rv'])for r in lines))
if __name__=='__main__':run(*[Path(x)for x in sys.argv[1:]])
