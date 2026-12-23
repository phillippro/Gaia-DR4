"""Stage the static GitHub Pages branch and a standalone course archive from SHA256SUMS.

From transit-lab/ run python build_site.py ../site
Use a new directory. No raw data directories or local secrets are copied into the web root.
"""
from pathlib import Path
import sys, hashlib, shutil, zipfile
root = Path(__file__).resolve().parent
dest = Path(sys.argv[1] if len(sys.argv)>1 else '../site').resolve()
if dest.exists() and any(dest.iterdir()):
    raise SystemExit('Use an empty output directory')
files = []
for line in (root / 'SHA256SUMS').read_text().splitlines():
    digest, name = line.split('  ', 1)
    p = (root / name).resolve()
    if root not in p.parents or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
        raise SystemExit('File mismatch: ' + name)
    files.append(name)
site = dest / 'transit-lab'
site.mkdir(parents=True, exist_ok=True)
(dest / '.nojekyll').write_text('\n')
(dest / 'index.html').write_text("""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Gaia DR4 · Repeat Transit Lab</title>
<meta http-equiv="refresh" content="0; url=./transit-lab/">
<p><a href="./transit-lab/">Gaia DR4 重复凌星实验 · Repeat Transit Lab</a></p></html>
""", encoding="utf-8")
for name in ('Gaia_Transit_Explorer.html','Gaia_Transit_Explorer_EN.html',
             'Gaia_Transit_Guide_CN.pdf','Gaia_Transit_Guide_EN.pdf','Gaia_Transit_Student_Catalog.csv'):
    assert name in files
    shutil.copyfile(root / name, site / name)
shutil.copyfile(site / 'Gaia_Transit_Explorer.html', site / 'index.html')
shutil.copyfile(site / 'Gaia_Transit_Explorer_EN.html', site / 'en.html')
with zipfile.ZipFile(site / 'Gaia_Transit_Lab_Bilingual.zip', 'w') as archive:
    for name in sorted(files + ['SHA256SUMS']):
        info = zipfile.ZipInfo('transit-lab/' + name, (2026,12,23,0,0,0))
        info.external_attr = (0o100755 if name == 'run.sh' else 0o100644) << 16
        archive.writestr(info,(root / name).read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
print('Course package:',len(files)+1,'files. Site:',dest)
# Serve the package as cache-safe parts. The user's browser verifies and saves one ZIP.
import json
z = site / 'Gaia_Transit_Lab_Bilingual.zip'
raw = z.read_bytes()
digest = hashlib.sha256(raw).hexdigest()
parts = []
step = 11_750_000
for start in range(0, len(raw), step):
    name = 'lab-' + digest[:12] + '-' + str(len(parts)+1) + '.bin'
    parts.append(name)
    (site / name).write_bytes(raw[start:start+step])
z.unlink()
page = (root / 'download_template.html').read_text(encoding='utf-8')
page = page.replace('__PARTS__',json.dumps(parts)).replace('__SHA__',digest)
(site / 'download.html').write_text(page.replace('__MB__', f'{len(raw)/1e6:.1f}'),encoding='utf-8')
