"""Build and validate the local research reader. No external requests."""
from pathlib import Path
from html.parser import HTMLParser
import markdown,re,base64,hashlib,csv,json,ast
def read(name):
 return list(csv.DictReader(open('results/'+name+'.csv')))
def render(name):return markdown.markdown(Path(name+'.md').read_text(),extensions=['tables','toc','fenced_code'])
body=render('REPORT').replace('href="METHODS.md"','href="#methods"')
methods=render('METHODS').replace('href="REPORT.md"','href="#top"')
class Links(HTMLParser):
 def __init__(self):
    super().__init__();self.links=[];self.ids=set()
 def handle_starttag(self,tag,attrs):
    a=dict(attrs)
    if 'id' in a:self.ids.add(a['id'])
    if tag in ['a','img']:self.links.append(a.get('href',a.get('src')))
for name in ['REPORT','METHODS']:
 parser=Links();parser.feed(render(name))
 for h in parser.links:
    if not h.startswith(('https://','#')):assert Path(h).exists(),h
css="""
:root{--navy:#142f47;--slate:#496173;--green:#006e67;--line:#d4e0e5}
*{box-sizing:border-box}body{margin:0;color:var(--navy);background:#fff;font:17px/1.61 system-ui,sans-serif}
main,header{max-width:980px;margin:auto;padding:0 34px}
header{padding-top:34px;display:flex;gap:12px;justify-content:space-between;flex-wrap:wrap;color:var(--green);font-size:14px;font-weight:650}
h1,h2{line-height:1.16;text-wrap:balance;letter-spacing:-.027em}
h1{font-size:clamp(2rem,4vw,3.2rem);margin:.75em 0 .6em}
h2{font-size:1.7rem;border-top:1px solid var(--line);padding-top:1em;margin-top:1.6em}
h1+p{font-size:1.13em}h1+p+p{color:var(--slate);font-size:.87em}
p{max-width:86ch}a{color:var(--green);text-underline-offset:3px}
img{display:block;width:100%;height:auto;margin:32px auto}nav a{margin-left:14px}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:.91em;width:100%;line-height:1.38;font-variant-numeric:tabular-nums}
tr{border-bottom:1px solid var(--line)}tr:nth-child(even){background:#f1f6f7}td,th{padding:.65em;text-align:right}
th{color:white;background:var(--navy);font-size:.94em}td:first-child,th:first-child{text-align:left}
section{padding-bottom:48px}#methods{font-size:.93em;border-top:5px solid var(--green);margin-top:42px}#methods h1{font-size:2em}
@media(max-width:650px){main,header{padding-left:17px;padding-right:17px}body{font-size:16px}nav a{margin:0 12px 0 0}}
@media print{main,header{max-width:none;padding:0}body{font-size:10pt}h2{break-after:avoid}img,table{break-inside:avoid}nav{display:none}.scroll{overflow:visible}#methods{break-before:page}}
"""
page='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Gaia K2A0 | Six validation targets</title><style>'+css+'</style><body id="top"><header><span>GAIA DR4 &nbsp; / &nbsp; K2A0 &nbsp; / &nbsp; SIX TARGETS</span><nav><a href="#methods">Methods</a><a href="results/blind_summary.csv">Results CSV</a><a href="results/paired.csv">Visit plan</a></nav></header><main>'+body+'<section id="methods">'+methods+'<a href="#top">Back to findings ↑</a></section></main></body></html>'
page=page.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>')
v=Links();v.feed(page)
for h in v.links:
 if h.startswith('#'):assert h[1:] in v.ids,h
 elif not h.startswith('https://'):assert Path(h).exists(),h
page=re.sub('src="(plots/[^"]+.png)"',lambda m:'src="data:image/png;base64,'+base64.b64encode(Path(m[1]).read_bytes()).decode()+'"',page)
assert page.count('data:image/png')==4 and page.count('<table>')==4
Path('index.html').write_text(page)
for p in Path('src').glob('*.py'):ast.parse(p.read_text())
assert len(read('pi/joint'))==30 and len(read('physical'))==9 and len(read('limits'))==5
assert len(read('blind'))==30 and sum(int(r['converged']) for r in read('blind_summary'))==27
assert sum(int(r['near_wins']) for r in read('blind_summary'))==2 and all(float(r['aggregate'])>1 for r in read('blind_summary'))
assert len(read('paired'))==10 and len(read('pairs_tested'))==1080
assert len(read('tau_lines'))==20 and len(read('tau_compare'))==9 and len(read('optical'))==13
assert all(int(r['n'])>=500 for r in read('optical'))
assert len(read('stkm_forecast'))==210 and all(float(r['min_gap'])==0 for r in read('stkm_forecast'))
paths=[p for p in sorted(Path('.').rglob('*')) if p.is_file() and '__pycache__' not in str(p) and p.name not in ['SHA256SUMS','local-checksums.txt','.DS_Store'] and not p.name.endswith('.pyc')]
Path('local-checksums.txt').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in paths))
print(len(paths),'files indexed,',len(v.links),'references, four figures, four tables and result counts checked')
