"""List literature and external resources by section. No downloads."""
import csv,re
from pathlib import Path
d=Path(__file__).resolve().parents[1]
def index():
    seen=set()
    for name in ('METHODS.md','REPORT.md','SOURCES.md','REPRODUCTION.md'):
        current=''
        for line in (d/name).read_text().splitlines():
            if re.match('^#{1,2} ',line):current=line.lstrip('# ')
            for label,url in re.findall(r'\[([^\[\]]+)\]\((https?://[^)\n]+)\)',line):
                if (url,current)in seen:continue
                seen.add((url,current))
                yield (name,current,label,url)
if __name__=='__main__':
    rows=list(index())
    with (d/'provenance'/'reading.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(('document','section','citation','url'));w.writerows(rows)
    print(len(rows),'section links to',len(set(t[-1]for t in rows)),'locations')
