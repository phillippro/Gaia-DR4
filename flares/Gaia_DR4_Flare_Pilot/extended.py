from pathlib import Path
import os
base=Path.cwd()
os.makedirs('extension',exist_ok=True)
for f in ['analyze.py','stats.py','clean.py','stars.csv','extra.csv','flare_nss.csv']+[x.name for x in base.glob('b*.zip')]:
 target=base/'extension'/f
 if not target.exists():target.symlink_to(base/f)
os.chdir('extension')
exec(open('analyze.py').read().replace("['p','e']","['b','bs0','bs4','bs8']").replace('read("p"','read("b"').replace('tag.startswith("a")','tag.startswith("bs")'))
for k in ['stats.py','clean.py']:
 exec(open(k).read().replace('if (~ev.VIM).any():test(ev[~ev.VIM])',''))
