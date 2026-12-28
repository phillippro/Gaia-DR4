"""Reconstruct the first 96 flagged G=6–9 sources when a TAP join times out."""
import csv
import json
from select_sample import DATA, RAW

POOL = 'SELECT source_id,random_index,phot_g_mean_mag,bp_rp,ecl_lat,ecl_lon,parallax,parallax_error,radial_velocity,ruwe,astrometric_n_good_obs_al FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<9 AND phot_g_mean_mag>=6 AND random_index<4000000'

def first132():
    with (RAW/'pool6_candidates.csv').open() as f:
        rows = sorted(csv.DictReader(f),key=lambda a: int(a['random_index']))
    assert len(rows)==346 and len({a['random_index'] for a in rows})==346
    assert all(6<=float(a['phot_g_mean_mag'])<9 and int(a['random_index'])<4000000 for a in rows)
    return rows[:132]

def flag_query(rows):
    return ("SELECT source_id,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN ("+
            ','.join(a['source_id'] for a in rows)+")")

def make():
    rows=first132()
    with (RAW/'pool6_flags.csv').open() as f:
        flags={a['source_id']:a['has_epoch_astrometry'].lower() for a in csv.DictReader(f)}
    assert set(flags)=={a['source_id'] for a in rows} and set(flags.values())<={'true','false'}
    accepted=[dict(a,has_epoch_astrometry='true') for a in rows if flags[a['source_id']]=='true']
    assert len(accepted)>=96
    jobs={'pool6_candidates.csv':POOL,'pool6_flags.csv':flag_query(rows)}
    (DATA/'split_queries.json').write_text(json.dumps(jobs,indent=2)+'\n')
    with (RAW/'group_6.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(accepted[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(accepted[:96])
    print('Split query',len(accepted),'flagged in first 132. Last selected rank',accepted[95]['random_index'])

if __name__=='__main__':make()
