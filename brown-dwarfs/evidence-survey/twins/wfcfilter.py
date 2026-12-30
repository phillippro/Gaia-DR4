"""WFC3 archive selectors. Default to the original F814W reduction."""
from pathlib import Path
import os
BAND=os.environ.get('WFC_BAND','F814W')
assert BAND in ('F606W','F814W')
BLUE=BAND=='F606W'
HST=Path(__file__).resolve().parent/('hst606' if BLUE else 'hst')
EPS='STDPSF_WFC3UV_'+BAND+'.fits'
PSFSHA='131e6bd5ef1eef5305761fb27de6789a201825d8fb415175694085bb3351c28a' if BLUE else '33c328c7c3a04a754a43fa4059709930fef545394e23ccf6d536b25b8efaa16e'
URL='https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/STDPSFs/WFC3UV/'+EPS

