"""Run python survey_masses.py to regenerate survey_masses.csv (requires requests).

Stellar models in solar masses for a prior-sensitivity check only. The input
catalogues share Gaia data. Do not multiply these estimates as independent
likelihoods. StarHorse lists percentiles, de Laverny et al. quote Mass and
e_Mass. Preserve the flag strings. Source 3675257498632709248 has a different
DR2 identifier, matched here by position (<0.1 arcsec from the DR4 position).

VizieR/CDS (https://vizier.cds.unistra.fr/), Anders et al. 2019 (A&A 628 A94),
Anders et al. 2022 (A&A 658 A91), de Laverny et al. 2026 (A&A 711 A54).
"""
import csv
from pathlib import Path

import requests

URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
TABLES = ('I/349/starhorse', 'I/354/starhorse2021', 'J/A+A/711/A54/table1')
TARGETS = (
    ('3675257498632709248', '3675257494336266880', '190.9691985 -8.5302887'),
    ('1956818887114347904', '1956818887114347904', '334.6147250 +38.8476922'),
)


def lookup(dr4, dr2, position):
    params = {'-source': ','.join(TABLES), '-c': position, '-c.rs': 2,
              '-out.max': 100, '-out.add': '_r', '-out.all': 1}
    resp = requests.get(URL, params=params, timeout=60)
    resp.raise_for_status()
    table = None
    rows = {}
    for line in resp.text.splitlines():
        if line.startswith('#Name:'):
            table = line[6:].strip()
        elif line.startswith('_r\t'):
            header = line.split('\t')
        elif table in TABLES and line and line[0].isdigit():
            d = dict(zip(header, (v.strip() for v in line.split('\t'))))
            source = d.get('Source') or d.get('GaiaDR3')
            if source != (dr2 if table == TABLES[0] else dr4):
                continue
            if float(d['_r']) >= 0.1 or table in rows:
                raise ValueError(f'Ambiguous match for {dr4} in {table}')
            rows[table] = [dr4, table, source, d['_r']] + [
                d.get(key, '') for key in ('mass16', 'mass50', 'mass84', 'Mass',
                                            'e_Mass', 'FlagOut', 'FlagLRM')]
    if set(rows) != set(TABLES):
        raise ValueError(f'Missing {set(TABLES)-set(rows)} for {dr4}')
    return [rows[t] for t in TABLES]


if __name__ == '__main__':
    records = [row for target in TARGETS for row in lookup(*target)]
    with Path('survey_masses.csv').open('w', newline='', encoding='utf-8') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(('dr4_source_id', 'vizier_table', 'catalogue_source_id',
                    'sep_arcsec', 'mass16', 'mass50', 'mass84', 'Mass', 'e_Mass',
                    'FlagOut', 'FlagLRM'))
        w.writerows(records)
