"""Run in tau-ceti. Download into a fresh pilot input directory."""
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
import csv, io, math, tempfile, shutil

TARGET = '2452378776434477184'
P = Path(__file__).resolve().parent / 'Tau_Ceti_DR4_pilot'
Q = """SELECT TOP 15 source_id,ra,dec,phot_g_mean_mag,ruwe
FROM gaiadr4.gaia_source WHERE phot_g_mean_mag BETWEEN 7 AND 14
AND ruwe<1.2 AND 1=CONTAINS(POINT('ICRS',ra,dec),
CIRCLE('ICRS',26.008309,-15.933324,0.30)) ORDER BY phot_g_mean_mag"""
BASE = 'https://gea.esac.esa.int/'

def fetch(endpoint, params, path, fields, sid=None):
    url = BASE + endpoint + '?' + urlencode(params)
    with urlopen(url, timeout=180) as response:
        data = response.read()
    rows = list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
    if not rows or not set(fields.split()) <= rows[0].keys():
        raise ValueError(f'Empty or incompatible archive response for {path.name}')
    if sid and any(r.get('source_id', sid) != sid for r in rows):
        raise ValueError('Unexpected source_id')
    path.write_bytes(data)
    print(path.name, len(rows), url)
    return rows

def run():
    if any((P / k).exists() for k in ['refs','neighbors.csv','astro.csv',
            'EPOCH_PHOTOMETRY.csv','EPOCH_PHOTOMETRY_CCD.csv','transits.csv']):
        raise SystemExit('Use a clean copy. Existing pilot inputs or results found.')
    with tempfile.TemporaryDirectory(dir=P) as tmp:
        d = Path(tmp)
        (d/'refs').mkdir()
        rows = fetch('tap-server/tap/sync', dict(REQUEST='doQuery', LANG='ADQL',
                     FORMAT='csv', QUERY=Q), d/'neighbors.csv','source_id ra dec')
        def distance(r):
            dx = (float(r['ra'])-26.008309)*math.cos(math.radians(-15.933324))
            return math.hypot(dx, float(r['dec'])+15.933324)
        if len(rows)<6:
            raise ValueError('Fewer than six references')
        def get(sid, kind, path, fields):
            fetch('data-server/data', dict(RETRIEVAL_TYPE=kind,
                  ID='Gaia DR4 '+sid, FORMAT='csv'),path,fields,sid)
        for sid in [TARGET]+[r['source_id'] for r in sorted(rows,key=distance)[:6]]:
            if not sid.isdigit():
                raise ValueError('Invalid Gaia ID')
            get(sid,'EPOCH_ASTROMETRY',d/'astro.csv' if sid==TARGET else d/'refs'/(sid+'.csv'),
                'transit_id obs_time_tcb centroid_pos_al scan_pos_angle used_by_agis_al parallax_factor_al')
        for suffix, fields in [('', 'g_mag bp_mag rp_mag'),('_CCD','af_mag af_flux')]:
            k='EPOCH_PHOTOMETRY'+suffix
            get(TARGET,k,d/(k+'.csv'),'transit_id '+fields)
        for f in d.iterdir():
            shutil.move(str(f),str(P/f.name))

if __name__=='__main__':
    run()
