"""Make and test the small portable tau Ceti example from previously reduced inputs."""
from pathlib import Path
import argparse,hashlib,os,shutil,sys,tempfile,subprocess,zipfile
from reproduce import ROOT,TMP,environment
README="""Tau Ceti | Why 385.2 days survives a parallax fit
Research example from the 26 December 2026 working draft

Run python3 example.py in this folder with NumPy installed. No network or
specialized astronomy packages are required. The program solves the initial CCD
motion again for each withheld time group. It then refits the five visit terms
and compares an unchanged published orbit and a fit with four free coefficients.
The program checks the reported rounded values as a final test.

For the scan geometry alone run
python3 orbit_check.py --table out/tau_visits.tsv --label "Tau Ceti"

For a per-visit table with the external correction subtracted run
python3 correct.py out/tau_visits.tsv --method median > tau_corrected.tsv

The accepted CCD and visit designs already include the perspective convention of
the frozen study. CCD positions and errors are in mas. Median and weighted visit
responses, correction, and rms are in microarcseconds. The five columns are
east, north, mu_e, mu_n, pf. Use text for all identifiers. Angles in orbits.tsv
are degrees and the axis is in mas. Epoch and period are days from J2017.5 and
days, respectively. The trial is circular. Its omega fixes the phase at J2017.5.

Use correct.py on uncorrected signed AL visits only. Supply the columns source_id,
G, color (BP minus RP), fov (1 or 2), row (1 through 7), year_offset (Julian years
from J2017.5), ac_rate and zeta in the Gaia epoch table convention. An optional
column median or weighted gives the uncorrected visit in microarcseconds. The
default is the frozen 58-star model. Training stars use whole-star omission fits.
Use only for sensitivity checks on similar Gate 4 data. The nominal study range
is G = 2.81 to 3.81 and BP minus RP = 0.545 to 1.545, with at least 95 percent
Gate 4 CCDs. The warnings refer to the narrower observed predictor ranges.
This example checks astrometric predictions. No velocity likelihood is used.

Inputs from ESA Gaia DR4 and the project bright-star study. Tau Ceti elements
come from Kervella et al., Gaia Collaboration, 2026, Table A.8
https://arxiv.org/abs/2612.03619v2
See the Letter, the evidence supplement and the full analysis for selection,
limitations and citations. This example makes no claim of a planet.
"""
def build(target):
    parent=ROOT.parent/'independent_validation'
    items={k:(ROOT/k).read_bytes() for k in ['example.py','orbit_check.py','out/tau_visits.tsv','out/tau_ccd.tsv']}
    for k in ['correct.py','training/apply.py','inputs/calibration.json']:items[k]=(parent/k).read_bytes()
    items['training/__init__.py']=b''
    items['README.txt']=README.encode()
    data=(ROOT/'out/orbits.tsv').read_text().splitlines()
    row,=[z for z in data if z.split('\t')[0]=='Tau Ceti']
    items['out/orbits.tsv']=(data[0]+'\n'+row+'\n').encode()
    items['Manifest.sha256']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in sorted(items.items())).encode()
    TMP.mkdir(exist_ok=True)
    target.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        base=Path(td)
        with zipfile.ZipFile(base/'demo.zip','w') as z:
            for k,v in items.items():
                entry=zipfile.ZipInfo(k,date_time=(2026,12,26,0,0,0))
                entry.external_attr=0o100644<<16
                z.writestr(entry,v,compress_type=zipfile.ZIP_DEFLATED,compresslevel=8)
        with zipfile.ZipFile(base/'demo.zip') as z:
            assert z.testzip() is None and set(z.namelist())==set(items)
            for k in items:
                p=base/k;p.parent.mkdir(exist_ok=True);p.write_bytes(z.read(k))
        def run(*args):
            return subprocess.check_output([sys.executable,'-B',*args],cwd=base,env=environment()).decode()
        print(run('example.py'))
        assert '0.78409' in run('orbit_check.py','--table','out/tau_visits.tsv','--label','Tau Ceti')
        for m in ['median','weighted']:
            v=run('correct.py','out/tau_visits.tsv','--method',m).splitlines()
            assert len(v)==60 and 'corrected_uas' in v[0]
        shutil.copyfile(base/'demo.zip',target)
    print('Portable example verified',target.name,target.stat().st_size,'bytes')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=TMP/'Tau_Ceti_example.zip')
    build(p.parse_args().out)
