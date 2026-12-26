"""Optional regeneration of XP sample matrices. Requires GaiaXPy 3.0.0 and PhotPipe."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
import gaiaxpy
from gaiaxpy.xp_epoch_spectra import (load_epoch_spectra,load_calibration_libraries,
                                     evaluate_design,evaluate_aij)

def digest(file):
    with open(file,'rb') as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()

def main(lib):
    phot=pd.read_csv('inputs/phot.csv').set_index('transit_id')
    libs=load_calibration_libraries(lib)
    print('Loaded library',flush=True)
    h=digest(lib)
    for sid,vis in phot.groupby('source_id'):
        file=Path(f'inputs/{sid}.xml')
        ss=[s for s in load_epoch_spectra(file,disable_info=True)[sid] if s.transit_id in vis.index]
        epochs=evaluate_design(evaluate_aij({sid:ss},libs,full=True,disable_info=True),
                               disable_info=True).set_index('transit_id')
        out=dict(input_hash=digest(file),library_hash=h,version=gaiaxpy.__version__)
        for b in ('bp','rp'):
            rows=[]
            for s in ss:
                if s.xp.name.lower()!=b: continue
                row=epochs.loc[s.transit_id]
                a,d=row[b+'_a_ij'],row[b+'_design']
                if a is None or d is None: continue
                M=a@d
                y,e=np.asarray(s.flux,float),np.asarray(s.flux_error,float)
                use=(~s.outlier_mask)&np.isfinite(y+e)&(e>0)&np.isfinite(M).all(axis=1)
                if use.sum()<20: continue
                rows.append(dict(tid=s.transit_id,flux=y,error=e,mask=use,matrix=M))
            for key in rows[0]:
                out[b+'_'+key]=np.array([r[key] for r in rows])
            print(sid,b,len(rows),flush=True)
        np.savez_compressed(f'inputs/{sid}_response.npz',**out)
if __name__=='__main__': main(Path(sys.argv[1]))
