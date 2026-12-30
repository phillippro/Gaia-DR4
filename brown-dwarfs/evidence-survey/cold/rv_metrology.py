"""Audit the calibrations, detector time stamps and alternate RV extractions."""
from select_list import *
import tarfile,sys,io,hashlib,datetime
from astropy.io import fits
F=P/'esovel'
KEYS={'wave':'ESO DRS CAL TH FILE','dv':'ESO DRS CAL TH ABSOLUTE DV','rms':'ESO DRS CAL TH FIT RMS','lamp':'ESO DRS CAL TH LAMP OFFSET',
'ref':'ESO DRS DRIFT REF SPE','drift':'ESO DRS DRIFT SPE RV','used':'ESO DRS DRIFT RV USED','qc':'ESO DRS DRIFT QC','ordkill':'ESO DRS DRIFT NBORDKILL',
'snr':'ESO DRS SPE EXT SN50','meter':'ESO INS DET1 TMMEAN','when':'DATE-OBS','program':'ESO OBS PROG ID','target':'OBJECT','type':'ESO DPR TYPE'}
def reference(age,tag):
    if tag.startswith('HARPS.'):
        t=datetime.datetime.fromisoformat(age)
        t2=datetime.datetime.fromisoformat(tag.split('_')[0][6:])
        return (t-t2).total_seconds()/86400.
    return ''
def extract():
    D0=Path(sys.argv[1])/'hrlate'
    a=[]
    for u in rd(F/'harps21.csv'):
        if '_ccf_'not in u['member']:continue
        with tarfile.open(D0/u['archive'])as h:
            b=h.extractfile(u['member']).read()
        assert hashlib.sha256(b).hexdigest()==u['memberSHA']
        header=fits.getheader(io.BytesIO(b))
        r=dict(src=u['parent'],msc=header['MJD-OBS'])
        r.update({k:header.get(q,'')for k,q in KEYS.items()})
        for tag in ['ref','wave']:r[tag+'_days']=reference(r['when'],r[tag])
        print(r['when'][:10],r['qc'],r['ordkill'],r['dv'],r['wave_days'],r['ref_days'],r['drift'])
        a.append(r)
    assert len(a)==21
    save(F/'calibrations.csv',a)
if __name__=='__main__':extract()
