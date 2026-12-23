"""Calibrate Gaia public DR4 mean spectra to W/m²/nm via GaiaXPy 3."""
import pandas as pd
from gaiaxpy import calibrate
for tic in (52869343,63082902):
    x,g=calibrate(f'raw/{tic}_xp.fits',release='dr4',save_file=False)
    pd.DataFrame(dict(wavelength_nm=g,flux_Wm2nm=x['flux'].iloc[0],error_Wm2nm=x['flux_error'].iloc[0])).to_csv(f'{tic}_xp.csv',index=False)
