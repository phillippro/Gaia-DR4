"""Regenerate the TESS southern duo sample, using the published TeX data (stdlib)."""
import csv, re, io, urllib.request, tarfile, hashlib
from decimal import Decimal as D
from pathlib import Path
base = Path(__file__).resolve().parent
URL = 'https://arxiv.org/src/2310.17268'
checksums = {1:'3605386a91ca8f70ebf9d12e9b88a099e246a1cbcdb33ed0ed3ba5ed288378e8',
             4:'decae00de8223b58561c672dc159ef5efcbc3864c41d40ac3768db91c1851b34',
             5:'9f1cf5c25e47609504d40bc6f7c8d98ec939c068bf1e7b59b2d742591e8e0f44'}
def read_table(number):
    path = base / f'3.Results/table_{number}.tex'
    if not path.exists():
        with urllib.request.urlopen(URL,timeout=120) as response:
            with tarfile.open(fileobj=io.BytesIO(response.read())) as tar:
                for i,check in checksums.items():
                    f = f'3.Results/table_{i}.tex'
                    data = tar.extractfile(f).read()
                    if hashlib.sha256(data).hexdigest() != check:
                        raise ValueError('Source changed, verify version before updating.')
                    (base/f).parent.mkdir(exist_ok=True)
                    (base/f).write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == checksums[number]
    out=[]
    for line in path.read_text().splitlines():
        if not re.match(r'^\s*\d+\s*&',line):
            continue
        row = [item.strip() for item in line.split('\\\\')[0].split('&')]
        tic = re.search(r'id=(\d+)\}\{(\d+)\}',row[1])
        assert tic[1] == tic[2] and int(row[0])==len(out)+1
        row[1] = tic[1]
        out.append(row)
    assert len(out)==85
    return out

def write(filename,rows):
    with (base/filename).open('w',newline='',encoding='utf8') as handle:
        w=csv.DictWriter(handle,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def sector_value(s):
    number,sector = re.fullmatch(r'\s*([\d.]+)\s*\[(\d+)\]\s*',s).groups()
    return D(number),int(sector)

core,extras=[],[]
for host,events,model in zip(*map(read_table,checksums)):
    assert host[:2] == events[:2] == model[:2]
    idx,tic,toi,ra,dec,tmag=host[:6]
    assert 0<=float(ra)<360 and abs(float(dec))<=90
    t1,s1=sector_value(events[2])
    t2,s2=sector_value(events[3])
    (d1,sd1),(d2,sd2)=map(sector_value,events[4].split(','))
    duration=D(events[5])
    assert (s1,s2)==(sd1,sd2) and 1<=s1<=13 and 27<=s2<=42
    assert 1320 < t1 < 1690 and 2030 < t2 < 2470
    assert 0 < duration < 24 and 0 < min(d1,d2) <= max(d1,d2) < 25
    pmin,pmax=map(D,model[3].split(','))
    assert 0 < pmin <= pmax and abs(t2-t1-pmax)<D('.02')
    nss=model[7]
    note=[f'H24 #{idx}',f'S{s1}/S{s2}']
    if toi!='--': note.append(toi)
    if nss!='0':note.append(f'check Gaia DR3 NSS={nss} in A3')
    if tic in ('124029677','466206508'): note.append('confirmed planet in H24 §4.3.3')
    if tic=='349091983':note.append('one period in H24 §4.3')
    if max(d1,d2)>D('1.5')*min(d1,d2):note.append('depth ratio >1.5')
    if duration>10:note.append('A2 duration exceeds abstract range')
    core.append(dict(tic=tic,ra=ra,dec=dec,t1_bjd=t1+2457000,t2_bjd=t2+2457000,
                     duration_h=duration,depth_ppt=(d1+d2)/2,source='Hawthorn et al. 2024 A1-A3',
                     notes=' | '.join(note)))
    extras.append(dict(tic=tic,id_h24=idx,designation=toi.replace('--',''),ra=ra,dec=dec,
        tmag=tmag,n_sec=host[9],t1_btjd=t1,sector1=s1,t2_btjd=t2,sector2=s2,
        depth1_ppt=d1,depth2_ppt=d2,duration_h=duration,delta_t_d=t2-t1,
        pmin_h24_d=pmin,pmax_h24_d=pmax,n_alias_h24=model[4],
        nss_h24=nss,rv_amp_h24_kms=model[8].replace('--',''),snr_h24=model[9]))
assert len({r['tic'] for r in core})==85
write('candidates.csv',core)
write('hawthorn_detail.csv',extras)
print(f'{len(core)} signals, {2*len(core)} transit epochs, {sum(r["nss_h24"]!="0" for r in extras)} nonzero A3 NSS flags')
