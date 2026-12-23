import requests,zipfile,io
from pathlib import Path
url='https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-coefficients-for-photometric-error-renormalization.zip'
r=requests.get(url,timeout=60)
r.raise_for_status()
z=zipfile.ZipFile(io.BytesIO(r.content))
for f in z.namelist():
 print(f,len(z.read(f)))
Path('coefficients.zip').write_bytes(r.content)
