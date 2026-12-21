"""Validate sources and run small offline demonstrations in temporary copies."""
from pathlib import Path
import subprocess
import sys
import shutil
import tempfile

root = Path(__file__).resolve().parent
sources = [p for p in root.glob('*/*') if p.is_dir() and not p.parent.name.startswith('.')]
files = [f for d in root.iterdir() if d.is_dir() and not d.name.startswith('.') for f in d.rglob('*.py')]
for f in files:
    compile(f.read_bytes(), str(f), 'exec')
print(f'Compiled {len(files)} project sources', flush=True)
cases = [
    ('brown-dwarfs/gaia_dr4_bd', 'gaia_dr4_bd.py', '--test'),
    ('microlensing/Centauri_pilot', 'Centauri_pilot.py'),
    ('stellar-occultations', 'test.py'),
]
for folder, script, *args in cases:
    with tempfile.TemporaryDirectory() as tmp:
        work = shutil.copytree(root / folder, Path(tmp) / 'case')
        subprocess.run([sys.executable, script, *args], cwd=work, check=True, timeout=180)
print('Offline checks passed.')
