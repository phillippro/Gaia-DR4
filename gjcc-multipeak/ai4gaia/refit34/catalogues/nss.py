"""Query ESA TAP for the same Gaia IDs as the 34-source refit. Never pass counts as evidence."""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import time
import requests

URL = 'https://gea.esac.esa.int/tap-server/tap/sync'
TABLES = ('gaia_source nss_acceleration_astro nss_acceleration_astro_supp '
          'nss_two_body_orbit nss_two_body_orbit_supp nss_multiple_orbits '
          'nss_multiple_orbits_supp nss_non_linear_spectro nss_vim_fl '
          'nss_resolved_pair nss_resolved_pair_secondary nss_resolved_pair_supp '
          'nss_resolved_pair_supp_secondary nss_multiplicity').split()
FIELDS = ('solution_type significance gof parallax parallax_error pmra pmdec '
          'acceleration_ra acceleration_dec derivative_acceleration_ra derivative_acceleration_dec '
          'period period_error eccentricity eccentricity_error inclination semi_major_axis '
          'semi_major_axis_error source_id_secondary separation separation_au '
          'rv_n_obs_primary rv_n_good_obs_primary first_derivative_velocity '
          'first_derivative_velocity_error number_of_pairs related_sources').split()

def read_or_get(query, path):
    if path.exists():
        return path.read_bytes()
    for attempt in range(4):
        try:
            params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=10000,QUERY=query)
            response=requests.get(URL,params=params,timeout=90)
            response.raise_for_status()
            if not response.content.startswith((b'solution_id,', b'source_id,')):
                raise ValueError('Expected a Gaia CSV response.')
            path.write_bytes(response.content)
            return response.content
        except (requests.RequestException, ValueError):
            if attempt==3:
                raise
            time.sleep(2**attempt)

def write(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('targets',type=Path)
    p.add_argument('cache',type=Path,help='Use a fresh empty directory with each new source list.')
    p.add_argument('outdir',type=Path)
    args=p.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    args.cache.mkdir(parents=True,exist_ok=True)
    ids=[str(int(r['source_id'])) for r in csv.DictReader(args.targets.open())]
    assert len(set(ids))==len(ids)==34
    out=[]
    audit=[]
    for name in TABLES:
        table=name.removesuffix('_secondary')
        key='source_id_secondary' if name.endswith('_secondary') else 'source_id'
        cols='source_id,ref_epoch,ra,dec,pmra,pmdec,parallax' if name=='gaia_source' else '*'
        query=f'SELECT {cols} FROM gaiadr4.{table} WHERE {key} IN ({",".join(ids)})'
        raw=read_or_get(query,args.cache/(name+'.csv'))
        rows=list(csv.DictReader(io.StringIO(raw.decode())))
        assert len(rows)<10000 and all(r[key] in ids for r in rows)
        audit.append(dict(table=table,match_on=key,rows=len(rows),sources=len({r[key] for r in rows}),
                          sha256_response=hashlib.sha256(raw).hexdigest()))
        if name=='gaia_source':
            assert set(ids)=={r[key] for r in rows} and len(rows)==len(ids)
            assert all(float(r['ref_epoch'])==2017.5 for r in rows)
            (args.outdir/'gaia_source.csv').write_bytes(raw)
            continue
        for r in rows:
            keep={k:r[k] for k in FIELDS if k in r}
            out.append(dict(source_id=r[key],table=table,match_on=key,primary_id=r['source_id'],**keep))
    write(args.outdir/'nss_counts.csv',audit,audit[0].keys())
    out.sort(key=lambda r:(ids.index(r['source_id']),r['table']))
    write(args.outdir/'nss.csv',out,['source_id','table','match_on','primary_id',*FIELDS])
    print(len(out),'NSS rows for',len({r['source_id'] for r in out}),'unique sources')
if __name__=='__main__':
    main()
