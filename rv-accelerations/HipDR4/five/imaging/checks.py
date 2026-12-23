"""Companion catalogue, Gaia background and ExoFOP checks for HipDR4."""
from search import *
import re,gzip,sys
def catalogues(cache):
    points=sample()
    for cat,url,key in [('INT4','https://crf.usno.navy.mil/data_products/WDS/int4/int4_all2.txt.gz','usno1-2'),
                        ('WDS','https://crf.usno.navy.mil/data_products/WDS/wdsweb_summ2.txt','wdstext-2')]:
        data=fetch(url,None,key,cache); digest=hashlib.sha256(data).hexdigest()
        decoded=(gzip.decompress(data) if cat=='INT4' else data).decode('latin-1')
        matched={hip:[] for hip,*_ in points}
        lines=decoded.splitlines()
        n_parsed=0
        for i,line in enumerate(lines):
            xy=line[:18] if cat=='INT4' else line[112:130]
            if not re.match(r'^\d{6}\.\d\d[+-]\d{6}\.\d',xy):continue
            n_parsed+=1
            ra=15*(int(xy[:2])+int(xy[2:4])/60+float(xy[4:9])/3600)
            de=(1 if xy[9]=='+' else -1)*(int(xy[10:12])+int(xy[12:14])/60+float(xy[14:])/3600)
            for hip,r,d in points:
                sep=3600*math.hypot((r-ra)*math.cos(math.radians(de)),d-de)
                if sep<30:
                    matched[hip].append(f'{sep:.2f} arcsec, {line.strip()}' + (' / ' + lines[i+1].strip() if cat=='INT4' else ''))
                    print(hip,sep,line,lines[i+1],flush=True)
        print(cat,n_parsed,flush=True)
        assert n_parsed>20000
        for hip,r,d in points:
            yield dict(hip=hip,archive=cat,url=url,sha256=digest,parsed=n_parsed,matches_within_30as=len(matched[hip]),detail=' | '.join(matched[hip]))

def exofop(item):
    hip,r,d,cache=item
    v='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
    u='https://exofop.ipac.caltech.edu/tess/target.php'
    params={'-source':'IV/39/tic82','-c':f'{r} {d:+}','-c.rs':'20','-out':'TIC,RAJ2000,DEJ2000,Tmag,GAIA,HIP'}
    row=dict(hip=hip,tic='',url=u,status='failed',imaging_count='',spectroscopy_count='')
    try:
        data=fetch(v,params,'tic'+str(hip),cache)
        hits=[l.strip().split() for l in data.decode().splitlines() if re.match(r'^\s*\d+\s+',l)]
        q=[t for t in hits if t[-1]==str(hip)]
        if len(q)!=1:raise ValueError('no_unique_HIP')
        tic=q[0][0]
        row.update(tic=tic,url=u+'?id='+tic)
        d=fetch(u,{'id':tic},'fop'+str(hip),cache)
        result={k:int(n) for k,n in re.findall(r'href="#([^"]+)">[^<>]*<span class="super">(\d+)</span>',d.decode())}
        row.update(imaging_count=result['imaging'],spectroscopy_count=result.get('spect',''),status='OK')
    except Exception as e:row['status']=str(e)[:46]
    print(row,flush=True)
    return row
def main(cache):
    cache.mkdir(exist_ok=True,parents=True)
    with cf.ThreadPoolExecutor(4) as pool:
        futures=[pool.submit(exofop,(*s,cache)) for s in sample()]
        write('catalogues.csv',list(catalogues(cache)))
        write('exofop.csv',[f.result() for f in futures])
if __name__=='__main__':main(Path(sys.argv[1] if len(sys.argv)>1 else 'cache'))
