"""Read categorical outcomes in the earlier study. Never convert them into initial orbits."""
import argparse
import ast
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import HERE, RESULTS, read_table, save, paired

STUDY=HERE.parent/'hat-p-7-cascade'
PDF=STUDY/'postdoc/HAT-P-7_Postdoc_EN.pdf'
LABELS=HERE/'inputs/earlier_1myr.tsv'
# Tick labels transcribed left to right from Fig. 7. Page 15 explicitly names
# six draws in which all four B-present phases cross; no other phase crosses.
EXTERIOR=(64,58,57,50,65,53,54,59,67,69,56,62,70,52)
CROSS={53,54,58,62,64,65}
STOPS=('disruption','encounter','lost','wide')
NAMES=('screen','bound','HJ',*STOPS)


def ranges(mask):
    """Contiguous runs of True, ending at the first excluded index."""
    change=np.diff(np.r_[0,mask.astype(int),0])
    return list(zip(np.flatnonzero(change>0),np.flatnonzero(change<0)))


def read_cells(rgb,names,colors):
    # Accept only exact palette matches. The cores of all 192 cells must be solid.
    ids=np.full(rgb.shape[:2],-1,dtype='i1')
    assert len(colors)==len(set(colors))==len(names)==7 and set(names)==set(NAMES)
    for code,color in enumerate(colors):
        exact=(rgb==list(bytes.fromhex(color[1:]))).all(axis=2)
        ids[exact]=code
    marked=ids>=0
    columns=ranges(marked.sum(axis=0)>400)
    rows=ranges(marked.sum(axis=1)>800)
    assert len(columns)==24 and len(rows)==8
    records=[]
    for i,(left,right) in enumerate(columns,50):
        assert 60<=right-left<=65
        for row,(top,bottom) in enumerate(rows):
            assert 65<=bottom-top<=75
            core=ids[top+3:bottom-3,left+3:right-3]
            assert core.size>=3000 and core.min()==core.max()>=0
            B,phase=divmod(row,4)
            records.append(dict(j=8*(i-50)+2*phase+B,id=i,phase=phase,B=B,
                                status=names[int(core[0,0])],qc0_gt10=int(i in EXTERIOR),
                                c10_early=int(B==1 and i in CROSS) if i in EXTERIOR else np.nan))
    return pd.DataFrame(records).sort_values('j').reset_index(drop=True)


def verify_panel(rgb):
    """Check the qualitative marker positions against the labels and p. 15 text."""
    green=(rgb==[5,134,121]).all(axis=2)
    green[:60,:750]=False   # legend
    orange=(rgb==[192,91,38]).all(axis=2)
    bands=ranges(orange.sum(axis=1)>800)
    columns=ranges(green.any(axis=0))
    assert len(bands)==1 and len(columns)==len(EXTERIOR)==14
    above,below=bands[0]
    for key,(a,b) in zip(EXTERIOR,columns):
        y=np.nonzero(green[:,a:b])[0]
        assert len(y)>100 and (y.min()>=below if key in CROSS else y.max()<above)


def extract():
    """Use the embedded lossless rasters, without PDF rendering or resampling."""
    import fitz
    assert sha256(PDF.read_bytes()).hexdigest()=='c4b62b8d1bbffa22fe16d6385c99a4a2e1a1e1097d4442345d8327cb32fa8d33'
    tree=ast.parse((STUDY/'batch/figures.py').read_text())
    func=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='fate')
    palette={k.targets[0].id:ast.literal_eval(k.value) for k in func.body
             if isinstance(k,ast.Assign) and isinstance(k.targets[0],ast.Name)
             and k.targets[0].id in ('names','colors')}
    with fitz.open(PDF) as doc:
        def raster(number,digest):
            info,=doc[number-1].get_image_info(xrefs=True)
            pix=fitz.Pixmap(doc,info['xref'])
            raw=pix.samples
            assert pix.n==3 and sha256(raw).hexdigest()==digest
            return np.frombuffer(raw,'u1').reshape(pix.height,pix.width,3)
        assert '53, 54, 58, 62, 64' in doc[14].get_text()
        assert 'and 65 crossed that threshold with B. No matched control crossed.' in doc[14].get_text()
        verify_panel(raster(15,'272ad288e4544e0ebb4510594c2cc8f4bbb0a4e97966d0be2e866094dce155f9'))
        z=read_cells(raster(14,'0c29faa490deb95f607c41c2d4973d0ef1f9cb96beead15bb4c0c815190c09a1'),**palette)
    validate(z)
    return z


def validate(z):
    """Cross-check printed totals on pages 13–16 and every hot-Jupiter identifier."""
    assert list(z.j)==list(range(192))
    assert (z.j==8*(z.id-50)+2*z.phase+z.B).all()
    assert z.phase.between(0,3).all() and z.B.isin([0,1]).all()
    assert z.qc0_gt10.eq(z.id.isin(EXTERIOR).astype(int)).all()
    assert z.c10_early.isna().eq(z.qc0_gt10==0).all()
    assert z.c10_early.eq(1).eq(z.id.isin(CROSS)&z.B.eq(1)).all()
    assert z.c10_early.dropna().isin([0,1]).all()
    assert list(z.j[z.status=='HJ'])==[27,35,37,174,178,182]
    assert set(z.status)==set(NAMES)
    counts=z.groupby(['status','B']).size().unstack(fill_value=0)
    assert counts.loc[list(NAMES)].values.tolist()==[
        [56,41],[1,1],[3,3],[9,14],[1,2],[22,28],[4,7]]


def run(folder=RESULTS):
    z=read_table(LABELS)
    validate(z)
    for label in NAMES:
        z[label]=z.status.eq(label).astype(int)
    z['other_stop']=z.status.isin(STOPS).astype(int)
    rows=[]
    for name,x in [('all',z),('qc0_gt10',z[z.qc0_gt10==1]),('qc0_le10',z[z.qc0_gt10==0])]:
        for endpoint in [*NAMES,'other_stop']+(['c10_early'] if name=='qc0_gt10' else []):
            rows.append(dict(sample='earlier',age=1_000_000,subset=name,**paired(x,endpoint)))
    out=pd.DataFrame(rows)
    allrows=out[out.subset=='all'].set_index('endpoint')
    assert allrows.loc['HJ',['without','with_B','only0','only1','p_flip']].tolist()==[3,3,3,3,1.]
    assert allrows.loc['HJ',['lo95_pp','hi95_pp']].tolist()==[-6.25,6.25]
    stops=allrows.loc['other_stop']
    assert (stops.without,stops.with_B,stops.p_flip)==(36,51,.0625)
    assert np.allclose([stops.lo95_pp,stops.hi95_pp],[3.125,100*29/96])
    save(out,folder/'earlier_contrasts.tsv')
    return out


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extract',type=Path,help='Read the published figure into a new TSV')
    parser.add_argument('--verify-figure',action='store_true',help='Compare every cell to the supplied labels')
    args=parser.parse_args()
    if args.extract:
        if args.extract.exists(): raise FileExistsError(args.extract)
        save(extract(),args.extract)
    elif args.verify_figure:
        pd.testing.assert_frame_equal(extract(),read_table(LABELS),check_exact=True)
        print('Verified all 192 earlier outcome labels and both initial-pericentre groups.')
    else:
        print(run()[['subset','endpoint','without','with_B','delta_pp','p_flip']].to_string(index=False))
