"""Select nearby DR4 control stars before reading their epoch measurements.

The frame tie excluded this cone. Reuse the separate validation list for a
different test, using only within-transit contrasts of along-scan measurements.
"""
from pathlib import Path
import csv, sys, json
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'work'
OUT=WORK/'inference'/'gates'
SRC='5000774703569900800'
URL="https://gea.esac.esa.int/data-server/data?ID={}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA"


def selection():
    target,=list(csv.DictReader((WORK/'inference/gaia_source.csv').open()))
    controls=list(csv.DictReader((WORK/'posterior/controls.csv').open()))
    assert target['source_id']==SRC
    keys={'mag':float(target['phot_g_mean_mag']),'bp_rp':float(target['bp_rp'])}
    sample=[c for c in controls if c['source_id']!=SRC and
             all(c[k] and abs(float(c[k])-v)<=.30 for k,v in keys.items())]
    assert len({c['source_id'] for c in sample})==len(sample)==102
    return sample


def manifest():
    OUT.mkdir(parents=True,exist_ok=True)
    s=selection()
    with (OUT/'controls.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(s[0]));w.writeheader();w.writerows(s)
    requests={}
    ids=[a['source_id'] for a in s]
    for i in range(0,len(ids),17):
        group=ids[i:i+17]
        requests[f'field_{i//17:02d}.xml']=dict(ids=group,url=URL.format(','.join(group)))
    (OUT/'requests.json').write_text(json.dumps(requests,indent=2)+'\n')
    print(json.dumps(requests))


if __name__=='__main__':manifest()
