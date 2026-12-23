"""Conditional inclination checks using the original matched draws."""
import argparse
import csv
from pathlib import Path
import json
import numpy as np
from campaign import CHUNK, DIR, PRIMARY, TARGET, label
from simulate import geometry
from reduce import as_columns, crossing, load_record, tsv, wilson


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records', type=Path, default=DIR/'work'/'primary'/'records')
    parser.add_argument('--results', type=Path, default=DIR/'results')
    args = parser.parse_args()
    doc = json.loads((args.records/'manifest.json').read_text())
    with (args.results/'calibration.tsv').open() as f:
        cal = {r['law']: r for r in csv.DictReader(f, delimiter='\t')}
    answers = []
    for law in PRIMARY:
        cutoff = float(cal[law]['threshold'])
        constrained = float(cal[law]['power_constrained'])
        for h in (0, 1):
            name = label(law, h, TARGET)
            spec, = [s for s in doc['specs'] if s['label']==name]
            cosi = np.abs(np.concatenate([geometry(k)[:,2] for k in range(spec['count']//CHUNK)]))
            z = as_columns(load_record(args.records, spec))
            host = z['best_host']==h
            match = abs(1/z['best_period']-1./TARGET)<.5/doc['span_days']
            passed = host & match & (z['peak']>cutoff)
            exceed = z['peak']>constrained
            mass = np.array(spec['masses'])
            index = np.flatnonzero(mass==.179275).item()
            for i in range(4):
                lo, hi = i/4., (i+1)/4.
                sample = (cosi>=lo) & (cosi<hi)
                count = int(sample.sum())
                k = int(passed[index,sample].sum())
                lower, upper = wilson(k, count)
                blind = crossing(mass, passed[:,sample].mean(axis=1), .95)[0]
                pc = crossing(mass, exceed[:,sample].mean(axis=1), .95)[0]
                answers.append(dict(law=law, host='AB'[h], period_d=TARGET,
                                    abs_cos_i_min=lo, abs_cos_i_max=hi, trials=count,
                                    mass_mj=mass[index], recovered=k, recovery=k/count,
                                    low95=lower, high95=upper,
                                    above_constrained=int(exceed[index,sample].sum()),
                                    pc95=pc if np.isfinite(pc) else None,
                                    blind95=blind if np.isfinite(blind) else None))
    tsv(args.results/'inclination.tsv', answers)


if __name__=='__main__':
    main()
