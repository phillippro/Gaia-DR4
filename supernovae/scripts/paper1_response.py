"""Apply the official DR4 epoch matrices using the Gaia rather than Standard data model."""
import numpy as np
import pandas as pd
from pathlib import Path
from paper1_inputs import CACHE, SID, XP, ROOT, sha

RESPONSE=CACHE/'epoch_response.npz'


def build(library=CACHE/'calibrations.h5',path=RESPONSE):
    from gaiaxpy.xp_epoch_spectra import load_epoch_spectra,load_calibration_libraries,evaluate_design,evaluate_aij
    import gaiaxpy
    if not Path(library).is_file():
        raise FileNotFoundError(library)
    sid=SID['ASASSN-15lh']
    inp=XP/f'{sid}.xml'
    visits=pd.read_csv(ROOT/'data/gaia_dr4_sn_v3_transits.csv',dtype={'transit_id':'int64','source_id':'int64'})
    v=visits.loc[(visits.source_id==sid) & (visits.g_mjd<57205)].set_index('transit_id')
    spectra=load_epoch_spectra(inp,disable_info=True)
    samples=[sp for sp in spectra[sid] if sp.transit_id in v.index]
    libs=load_calibration_libraries(library)
    print('Library loaded',list(libs),flush=True)
    aij=evaluate_aij({sid:samples},libs,full=True,disable_info=True)
    epochs=evaluate_design(aij,disable_info=True).set_index('transit_id')
    output={'library':sha(library),'input':sha(inp),'version':gaiaxpy.__version__}
    for band in ('bp','rp'):
        records=[]
        for sp in samples:
            if sp.xp.name.lower()!=band:
                continue
            row=epochs.loc[sp.transit_id]
            a=row[band+'_a_ij']
            d=row[band+'_design']
            if a is None or d is None:
                print('No matrix',band,sp.transit_id)
                continue
            M=a@d
            y=np.asarray(sp.flux,float)
            e=np.asarray(sp.flux_error,float)
            use=(~sp.outlier_mask)&np.isfinite(y)&np.isfinite(e)&(e>0)&np.isfinite(M).all(axis=1)
            if use.sum()<20:
                continue
            assert M.shape[0]==len(y)==60
            records.append(dict(id=sp.transit_id,time=v.loc[sp.transit_id,'g_mjd'],matrix=M,
                                flux=y,err=e,use=use,pwl=sp.pwl))
        if not records:
            raise ValueError('No calibrated '+band+' records')
        for key in records[0]:
            output[band+'_'+key]=np.array([r[key] for r in records])
        print(band,output[band+'_matrix'].shape,output[band+'_time'],flush=True)
    np.savez(path,**output)


if __name__=='__main__':
    build()
