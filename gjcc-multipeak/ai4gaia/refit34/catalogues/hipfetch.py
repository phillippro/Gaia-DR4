"""Read legacy ESA TAP Hipparcos tables. Use hipcheck.py to propagate the catalogue."""
import argparse
from pathlib import Path
import requests
import csv
import io

def query(table,columns,rows,path):
    params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=130000,
                QUERY=f'SELECT {columns} FROM public.{table}')
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=params,timeout=150)
    r.raise_for_status()
    ids=[row['hip'] for row in csv.DictReader(io.StringIO(r.text))]
    assert len(ids)==len(set(ids))==rows, (len(ids),len(set(ids)),rows)
    path.write_bytes(r.content)
    print(table,len(ids))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    query('hipparcos_newreduction','hip,ra,dec,pm_ra,pm_de,hp_mag',117955,args.out/'hip2.csv')
    query('hipparcos','hip,rahms,dedms,ra,de,pmra,pmde,hpmag',118218,args.out/'hip1.csv')
