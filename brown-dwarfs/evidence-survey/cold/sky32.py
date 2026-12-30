"""Extract simultaneous HARPS A (target) and B (sky) CCFs.
These fibre labels are unrelated to the two stars. Each array's final
row is the pipeline sum, retained alongside the individual orders.
"""
from wave14 import *
def extract(root):
    src=rd(P/'spectra25/lamps.csv')
    tabs={r['src']:r for r in src}
    ccf=[];sky=[];rows=[]
    for r in rd(P/'spectra25/manifest.csv'):
        if r['key']!='w32':continue
        uid=r['src'];meta=tabs[uid]
        file=root/r['dir']/r['name']
        assert sha(file)==meta['digest']and meta['type'].startswith('STAR,SKY')
        row=dict(src=uid,when=meta['when'],mask=r['mask'],bjd=float(r['bjd']))
        with tarfile.open(file)as f:
            for target,label,group in [('A','star',ccf),('B','sky',sky)]:
                name,=[u for u in f.getnames()if u.endswith('_ccf_K5_'+target+'.fits')]
                dat=f.extractfile(name).read()
                a,h=fits.getdata(io.BytesIO(dat),header=True)
                assert a.shape==(73 if target=='A'else 72,161)
                assert np.isfinite(a).all()
                x=h['CRVAL1']+h['CDELT1']*(np.arange(a.shape[-1])+1.-h.get('CRPIX1',1.))
                assert abs(h['ESO DRS BJD']-row['bjd'])<3.e-7
                if group or label=='sky':assert np.max(abs(x-xref))<1.e-8
                xref=x
                row[label+'_hash']=hashlib.sha256(dat).hexdigest()
                for key in ['RVC','FWHM','CONTRAST','NOISE']:row[label+'_'+key]=h.get('ESO DRS CCF '+key,'')
                if target=='A':
                    assert row[label+'_hash']==meta['ccfSHA']
                    assert abs(float(r['rv'])-row['star_RVC'])<.00001
                    for j in ['START','END']:row['seeing_'+j]=h.get('ESO TEL AMBI FWHM '+j,'')
                    row['Moon_RA']=h['ESO TEL MOON RA'];row['Moon_Dec']=h['ESO TEL MOON DEC']
                    a1,d1,a2,d2=np.radians([131.22725,12.12978,row['Moon_RA'],row['Moon_Dec']])
                    row['Moon_sep']=np.degrees(np.arccos(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(a1-a2)))
                row[label+'_flux']=np.median(a[-1])
                row[label+'_rms']=np.std(a[-1])
                row[label+'_valid']=sum(np.ptp(a[:-1],axis=1)>0.)
                group.append(a)
        rows.append(row)
    assert len(ccf)==len(sky)==28
    np.savez_compressed(P/'spectra25/sky.npz',star=np.array(ccf),sky=np.array(sky),x=xref,ids=[r['src']for r in rows])
    save(P/'spectra25/sky.csv',rows)
if __name__=='__main__':extract(Path(sys.argv[1]))

