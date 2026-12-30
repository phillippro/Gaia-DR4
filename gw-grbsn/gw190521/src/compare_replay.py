"""Compare an independently replayed directory with the reference tables and figures.

Run in a clean checkout, passing a second directory containing the rerun.
Uses only the standard library. Optionally compare proof text using pdftotext.
"""
from pathlib import Path
import argparse,csv,json,math,subprocess,hashlib,zipfile
P=Path(__file__).resolve().parents[1]

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()
def read(path):
    if path.suffix=='.json':return json.loads(path.read_text())
    with path.open(encoding='utf-8-sig') as f:return list(csv.reader(f))

def compare(a,b,loc='',atol=1.e-7,rtol=1.e-7):
    if a==b:return
    if isinstance(a,(list,dict)):
        assert isinstance(b,type(a)) and len(a)==len(b),(loc,'shape mismatch')
        if isinstance(a,dict):assert a.keys()==b.keys(),loc
        for k in (a if isinstance(a,dict) else range(len(a))):
            yield from compare(a[k],b[k],loc+'/'+str(k),atol,rtol)
        return
    try:x,y=float(a),float(b)
    except (ValueError,TypeError):raise AssertionError((loc,'string mismatch',a,b))
    if isinstance(a,str) and a.isdigit() and len(a)>12:raise AssertionError((loc,'identifier changed'))
    assert math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,rel_tol=rtol,abs_tol=atol),(loc,a,b)
    yield dict(cell=loc,reference=x,replayed=y,absolute=abs(x-y),scaled=abs(x-y)/max(1.,abs(x),abs(y)))

def audit(other,proofs=False):
    if other.resolve()==P:raise ValueError('Supply a separate replay directory.')
    references=sorted(p for p in (P/'results').iterdir() if p.suffix in ('.csv','.json')
               and not p.name.startswith('steps_') and p.name not in ('raw_all.csv','origins.csv'))
    exact=[];near={};figures=[];proof=[]
    for f in references:
        g=other/'results'/f.name
        if digest(f)==digest(g):exact.append(f.name)
        else:
            d=list(compare(read(f),read(g),f.name))
            near[f.name]=dict(cells=len(d),max_scaled=max((r['scaled'] for r in d),default=0.),
                           largest=max(d,key=lambda r:r['absolute']) if d else None)
    for f in sorted((P/'figures').glob('*.pdf')):
        g=other/'figures'/f.name
        assert g.is_file()
        figures.append(dict(file=f.name,byte_match=digest(f)==digest(g)))
    supporting=[]
    for folder,pattern in [('checks','peak*'),('checks','common_psf*.csv'),('checks','airmass*'),('checks','host_times.csv'),
                           ('figure_data','fig?.zip'),('figure_data','*.txt')]:
        for f in sorted((P/folder).glob(pattern)):
            g=other/folder/f.name
            assert g.is_file(),g
            identical=digest(f)==digest(g)
            record=dict(file=folder+'/'+f.name,byte_match=identical)
            if not identical and f.suffix=='.csv':
                changes=list(compare(read(f),read(g),f.name))
                record['numeric_changes']=len(changes)
                record['max_scaled']=max((r['scaled'] for r in changes),default=0.)
            if not identical and f.suffix=='.zip':
                # Different zlib versions can encode the same table differently.
                with zipfile.ZipFile(f) as z,zipfile.ZipFile(g) as other_zip:
                    assert sorted(z.namelist())==sorted(other_zip.namelist())
                    record['payload_match']=all(z.read(k)==other_zip.read(k) for k in z.namelist())
            supporting.append(record)
    assert len(supporting)==16
    assert (P/'manuscript/forecasts.tex').read_bytes()==(other/'manuscript/forecasts.tex').read_bytes()
    if proofs:
        def pages(path):return subprocess.check_output(['pdftotext','-layout',str(path),'-'])
        for f in sorted((P/'output/pdf').glob('Gaia_GW190521*.pdf')):
            text=pages(f)
            match=text==pages(other/'output/pdf'/f.name)
            assert match and b'??' not in text and b'GW190521' in text
            proof.append(dict(file=f.name,layout_text_match=match,pages=text.count(b'\f')))
        assert len(proof)==2
    return dict(compared_tables=len(references),byte_match_tables=len(exact),within_tolerance=near,
                tolerance_absolute=1.e-7,tolerance_relative=1.e-7,typeset_table_match=True,
                figures=figures,proofs=proof,supporting_files=supporting)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('replay',type=Path)
    p.add_argument('--proofs',action='store_true')
    a=p.parse_args()
    print(json.dumps(audit(a.replay,a.proofs),indent=2))
