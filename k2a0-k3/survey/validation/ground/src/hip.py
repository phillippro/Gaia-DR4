from positions import *
from zipfile import ZipFile
import io
hip={a['hip']:a for a in read('raw/hip.csv')}
signals={a['source_id']:a for a in read('../../output/strong_signals.csv')}
out=[]
import sys
from contextlib import nullcontext
with (ZipFile(sys.argv[1]) if len(sys.argv)>1 else nullcontext()) as z:
    for a in read('results/hgca.csv'):
        k=a['sid']
        n=a['hip_id']
        name=f'H{int(n):06}'
        member=f'ResRec_JavaTool_2014/{name[:4]}/{name}.d'
        path=Path('raw/'+name+'.d')
        data=path.read_bytes() if z is None else z.read(member)
        if z is not None:path.write_bytes(data)
        rows=np.loadtxt(io.BytesIO(data))
        r=rows[rows[:,6]>0]
        p=signals[k]
        tt=r[:,1]*365.25
        pos0=hip[n]
        d,sid=closest(float(pos0['ra']),float(pos0['de']),1991.25)
        assert sid==k and d<3
        out.append(dict(source_id=k,hip=n,hd=pos0['hd'],hip1991_sep_arcsec=round(d,3),edr3_sep_arcsec=a['sep_arcsec'],hgca_chisq=round(float(a['chisq']),2),file=name+'.d',solution_type=data.decode().splitlines()[6].split()[5],n_rows=len(rows),n_positive_sigma=len(r),orbit_groups=len(set(r[:,0])),start_year=round(1991.25+min(r[:,1]),4),end_year=round(1991.25+max(r[:,1]),4),span_days=round(np.ptp(tt),1),median_sigma_mas=round(np.median(r[:,6]),2),P3_screen_days=round(float(p['bestP']),4),screen_amp_mas=round(float(p['amp']),4)))
write('results/hipparcos.csv',out)
