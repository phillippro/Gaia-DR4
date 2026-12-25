"""Regenerate the scientific tables locally from compact records. Never starts a job."""
import argparse
import contextlib
import io
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

import analyse
import audit
import continuation
import decay
import diagnostics
import host
import historical
import from_start
import incidence
import mechanism
import pair_states
import paths
import retro
import survivors
import settings

HERE=analyse.HERE
REFERENCE=analyse.RESULTS
FIXED=('control.tsv','no_c.tsv','sacct.psv','start_build.json','local_build.json')
OUTPUTS=('outcomes','latest','contrasts','agreement','captures','sequence','order',
         'ordered_contrasts','disruption_sensitivity','control_contrasts','control_agreement',
         'stability_inputs','stability_contrasts','thresholds','screen_agreement',
         'no_c_contrasts','overlap','step_comparison','continuation_history',
         'continued_outcomes','continued_contrasts','agreement_outcomes','agreement_contrasts','draw65',
         'tilts','tilt_summary','tidal_scales','draws','approaches','approach_contrasts','decay_check',
         'survivors','setting_patterns','setting_counts','returns','incidence','loss_history','census',
         'endpoint_checks','wide_exits','cascade','host_check','host_states','host_decay',
         'start_comparison','stability_agreement','host_build_check','sampled_matches','earlier_contrasts',
         'pairs_2myr')


def stage(folder):
    if folder.resolve()==REFERENCE.resolve(): return
    folder.mkdir(parents=True,exist_ok=True)
    if any(folder.iterdir()):
        raise ValueError('Choose a fresh or empty output directory')
    for p in sorted(REFERENCE.glob('*.tsv.gz'))+[REFERENCE/x for x in FIXED]:
        shutil.copyfile(p,folder/p.name)
    shutil.copytree(REFERENCE/'anchors',folder/'anchors')


def generate(folder,main_age=10_000_000,verify=True):
    names=list(analyse.SETTINGS)
    horizons={g:[t for t in analyse.AGES if t<=(main_age if g=='main' else 2_000_000)] for g in names}
    analyse.analyse(names,horizons,folder,folder)
    mechanism.run(folder)
    diagnostics.run(folder)
    retro.study(folder)
    continuation.run(folder)
    diagnostics.combined_stability(folder)
    counts=continuation.counts_by_age(*(analyse.read_table(folder/(k+'.tsv'))
                                     for k in ['outcomes','agreement_outcomes','continued_outcomes']))
    analyse.save(counts,folder/'census.tsv')
    pair_states.run(folder)
    decay.run(folder)
    survivors.run(folder)
    host.run(folder)
    from_start.run(folder)
    historical.run(folder)
    incidence.run(folder)
    settings.run(folder)
    paths.run(folder)
    if verify:
        with contextlib.redirect_stdout(io.StringIO()):
            audit.main(folder,write_checks=True)
        print((folder/'audit.json').read_text())


def compare(folder):
    if folder.resolve()==REFERENCE.resolve():
        raise ValueError('Comparison requires an independent output directory')
    for name in OUTPUTS:
        old=analyse.read_table(REFERENCE/(name+'.tsv'))
        new=analyse.read_table(folder/(name+'.tsv'))
        pd.testing.assert_frame_equal(old,new,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-11)
        print(name,'OK',len(old))
    old=json.loads((REFERENCE/'audit.json').read_text())
    new=json.loads((folder/'audit.json').read_text())
    assert old.keys()==new.keys()
    for key,v in old.items():
        if isinstance(v,dict):
            assert new[key].keys()==v.keys()
            for field in v: assert np.isclose(v[field],new[key][field],atol=1.e-13,rtol=1.e-10)
        else: assert v==new[key],key
    print('Verified',len(OUTPUTS),'tables and audit.json')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'work/rebuilt',help='fresh directory')
    args=parser.parse_args()
    if args.out.resolve()==REFERENCE.resolve():
        raise ValueError('Refusing to overwrite the reference results')
    if not __debug__: raise RuntimeError('Assertions must be active for this audit')
    stage(args.out)
    generate(args.out)
    compare(args.out)
