"""Reproduce the additional-target table from the adjacent Gaia survey."""
import csv
from math import pi
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'moons' / 'results'
AU_M = 149597870700
ALREADY_STUDIED = {'6212595980924278144'}  # 2M1510 B, only overlap with the four-system report
# Published relative positions in the local imaging analyses. Positive matches only.
# SCR is from moons/METHODS.md. Others are from the primary variants of
# gdr4/gaia-imaging-20261224/tables/search.csv (2026-12-24 snapshot).
IMAGING = {'6439125097428575360': 4, '1384769478538401280': 7,
           '5125415028162047488': 2, '4914632365579874432': 2,
           '149629479408410240': 2, '2633449095780158720': 1}


def read(name):
    with (DATA / (name + '.csv')).open(encoding='utf-8') as handle:
        yield from csv.DictReader(handle)


def main():
    survey = {r['source_id']: r for r in read('searched')}
    trials = {(r['source_id'], float(r['period_d'])): r for r in read('expanded_recovery')
              if r['scope'] == 'expanded' and float(r['moon_mj']) == 1}
    rows = []
    for pair in read('expanded_joint_inputs'):
        sid = pair['source_id']
        if pair['status'] != 'test' or sid in ALREADY_STUDIED:
            continue
        s = survey[sid]
        assert s['companion_id'] == pair['companion_id']
        row = {k: pair[k] for k in ('name', 'source_id', 'companion_id', 'formal_pair',
                                    'target_visits', 'ref_visits')}
        row.update({k: s[k] for k in ('companion', 'sep_arcsec', 'spt_opt', 'spt_ir',
                                      'host_mj', 'mass_basis', 'unreliable', 'median_visit_mas')})
        row['known_relative_positions_local'] = IMAGING.get(sid, '')
        for period in (100, 300):
            t = trials[sid, period]
            a = float(t['axis_mas'])
            k = 2 * pi * a / float(t['parallax_mas']) * AU_M / (period * 86400)
            assert 0 <= int(t['correct']) <= int(t['n']) == 256
            row[f'axis_1mj_{period}d_mas'] = round(a, 6)
            row[f'edge_on_K_1mj_{period}d_mps'] = round(k, 2)
            row[f'gaia_correct_1mj_{period}d_of_256'] = int(t['correct'])
        row.update({k: s[k] for k in ('note', 'source_url')})
        rows.append(row)
    rows.sort(key=lambda r: (-r['gaia_correct_1mj_300d_of_256'], r['name']))
    pairs = {tuple(sorted((r['source_id'],r['companion_id']))) for r in rows}
    assert len(rows) == len({r['source_id'] for r in rows})
    with (HERE / 'additional_targets.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), 'components in', len(pairs), 'distinct pairs')
    print([r['name'] for r in rows if r['known_relative_positions_local']])


if __name__ == '__main__':
    main()
