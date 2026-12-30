"""Inventory the Gemini pointings on the additional wide targets.

A cone hit is not proof that B fell on a usable detector pixel. Check
object, camera, size, flags and the sky footprints before any orbit fit.
See https://archive.gemini.edu/help/api.html for the archive interface.
"""
from select_list import *
from archive import sha
import sys,json,math,bz2,hashlib
W=D/'gemini'
BURL='https://archive.gemini.edu/file/'
def survey():
    ga={r['source_id']:r for r in rd(D/'gaia.csv')}
    G=[];science=[];raw=[];summ=[]
    for t in rd(P/'targets.csv'):
        k=t['key'];a=ga[t['a_id']];b=ga[t['b_id']]
        ra,dec=map(float,[b['ra'],b['dec']])
        s=100 if k=='w27'else min(85,round(float(t['sep'])+20))
        q=f'https://archive.gemini.edu/jsonsummary/ra={ra:.8f}/dec={dec:.8f}/sr={s}'
        G.append(dict(key=k,ra=ra,dec=dec,arcsec=s,url=q))
        file=W/(k+'.json');x=json.load(file.open())
        def offset(c,r):
            u=(r['ra']-float(c['ra']))*math.cos(math.radians(float(c['dec'])))
            v=r['dec']-float(c['dec'])
            return math.hypot(u,v)*3600.
        h=[r for r in x if r.get('observation_type')=='OBJECT'and r['present']]
        distinct={r['instrument']for r in h}
        summ.append(dict(**G[-1],n=len(x),objects=len(h),instruments=' '.join(sorted(distinct)),sha256=sha(file)))
        for r in h:
            d=dict(key=k,file=r['filename'],name=r['name'],size=r['file_size'],md5=r['file_md5'],data_md5=r['data_md5'],
              date=r['ut_datetime'][:10],instrument=r['instrument'],program=r['program_id'],label=r['data_label'],
              ao=int(bool(r['adaptive_optics'])),obj=r.get('object'),t=r.get('exposure_time'),mode=r.get('mode'),
              released=r['release'],ra=r['ra'],dec=r['dec'],A=offset(a,r),B=offset(b,r),url=BURL+r['filename'])
            science.append(d)
            if (k=='w02'or (k=='w34'and d['ao'])) and r['instrument']=='NIRI' and r['reduction']=='RAW':
                assert r['release']<'2026-12-28' and r['filename'].endswith('.fits.bz2')
                raw.append(d)
    assert len(set(x['file']for x in raw))==len(raw)
    print(len(science),len(raw),sum(r['size']for r in raw))
    save(W/'queries.csv',G)
    save(W/'census.csv',summ)
    save(W/'science.csv',science)
    save(W/'niri.csv',sorted(raw,key=lambda v:v['file']))
def verify(root,part=False):
    obs=[]
    for r in rd(W/'niri.csv'):
        f=root/r['file']
        if part and not f.exists():continue
        raw=f.read_bytes();file=bz2.decompress(raw)
        assert file[:8]==b'SIMPLE  '
        assert hashlib.md5(raw).hexdigest()==r['md5']and hashlib.md5(file).hexdigest()==r['data_md5']
        assert f.stat().st_size==int(r['size'])
        obs.append(dict(key=r['key'],file=r['file'],nbytes=len(file),sha256=hashlib.sha256(raw).hexdigest(),
                        uncompressed=hashlib.sha256(file).hexdigest()))
    print('verified',len(obs),sum(r['nbytes']for r in obs))
    if not part:save(W/'niri_checks.csv',obs)
if __name__=='__main__':
    if len(sys.argv)==1:survey()
    else:verify(Path(sys.argv[1])/'niri','part'in sys.argv)
