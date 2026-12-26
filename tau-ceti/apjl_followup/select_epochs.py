"""Identify the complete bright OrbitalAlternative population in the chosen window."""
from pathlib import Path
import csv,json
from urllib.parse import urlencode
R=Path(__file__).resolve().parent
def stream(n):
    with (R/'raw'/(n+'.csv')).open() as f:yield from csv.DictReader(f)
def select():
    records=[]
    for origin,table in [('supp','two_s'),('main','oa_m')]:
        c=next(r for r in stream('counts_nss_two_body_orbit'+('_supp' if origin=='supp' else '')) if r['solution_type']=='OrbitalAlternative')
        rows=[r for r in stream(table) if r['solution_type']=='OrbitalAlternative']
        assert len(rows)==int(c['n'])==len({r['source_id'] for r in rows})
        for r in rows:
            if r['phot_g_mean_mag'] and float(r['phot_g_mean_mag'])<6 and 210<=float(r['period'])<510:
                records.append(dict(run=origin,**r))
    return records
def urls(ids,kind='EPOCH_ASTROMETRY',chunk=8):
    return ['https://gea.esac.esa.int/data-server/data?'+urlencode(dict(ID=','.join(ids[j:j+chunk]),RELEASE='Gaia DR4',RETRIEVAL_TYPE=kind,FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA')) for j in range(0,len(ids),chunk)]
def main():
    rows=select()
    ids=sorted({r['source_id'] for r in rows})
    print(len(rows),'rows and',len(ids),'stars.')
    (R/'out').mkdir(exist_ok=True)
    with (R/'out/targets.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(sorted(rows,key=lambda x:(x['run'],x['source_id'])))
    (R/'out/requests.json').write_text(json.dumps({f'epochs_{j:02d}.raw':u for j,u in enumerate(urls(ids))},indent=2)+'\n')
if __name__=='__main__':main()
