"""Retrieve the exact public ESA test input. No proprietary RV or Hip files."""
from urllib.request import urlopen
from pathlib import Path
import hashlib

url = 'https://raw.githubusercontent.com/esa/gaia-supdate/main/tests/test_data/perspective_acceleration/4472832822427129472_agis47_epoch_astrometry.parquet'
with urlopen(url, timeout=90) as response:
    data = response.read()
if hashlib.sha256(data).hexdigest() != '3c5ef8abc7d95b73005b2cc1b06c2de6acdf3c7ba969d87966ab7bc0256474ee':
    raise ValueError('ESA file changed. Verify release and schema before use.')
Path('agis47.parquet').write_bytes(data)
