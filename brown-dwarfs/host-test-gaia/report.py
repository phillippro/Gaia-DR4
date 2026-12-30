"""Build an offline report with embedded tables and a diagnostic plot."""
from pathlib import Path
import base64,re
import markdown
ROOT=Path(__file__).resolve().parent

def encode(url):
    p=ROOT/url
    if not p.is_file():raise FileNotFoundError(p)
    mime='image/png' if p.suffix=='.png' else 'text/csv' if p.suffix=='.csv' else 'application/json'
    return 'data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode()

def convert(file):
    t=markdown.markdown((ROOT/file).read_text(),extensions=['tables'])
    t=t.replace('href="METHODS.md"','href="#methods"')
    t=re.sub(r'href="((?:input|output)/[^"]+)"',lambda m:'download="'+Path(m[1]).name+'" href="'+encode(m[1])+'"',t)
    return t.replace('src="output/comparison.png"','src="'+encode('output/comparison.png')+'"')
style="""
body{font:17px/1.55 -apple-system,BlinkMacSystemFont,Arial,sans-serif;color:#172e43;background:#fafcfc;margin:0}
main{margin:2rem auto;max-width:970px;padding:2.2rem 4vw;background:white;border-top:4px solid #00766e}
h1{font-size:2.1rem;line-height:1.13;letter-spacing:-.04em;margin:0 0 1.2rem}
h3{font-size:1.32rem;line-height:1.3;margin:2rem 0 .5rem}
a{color:#006c66;text-underline-offset:3px}img{max-width:100%}
p,li{max-width:86ch}li{margin:.6rem 0}code{overflow-wrap:anywhere;font-size:.87em}
table{display:block;overflow:auto;font-size:15px;border-collapse:collapse;font-variant-numeric:tabular-nums}
th{color:white;background:#143c50;text-align:left}td,th{padding:.65rem .78rem;border-bottom:1px solid #d8e5e8}
tr:nth-child(even){background:#f1f6f7}section{padding-top:2rem;border-top:1px solid #56807d;margin-top:2.5rem}
small{display:block;color:#00766e;letter-spacing:.13em;font-weight:bold;margin-bottom:1.5rem}
@media print{body{font-size:11pt;background:white}main{margin:0;padding:0}section{break-before:page}tr,img{break-inside:avoid}h3{break-after:avoid}}
"""
html='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HD 206893 | Gaia epoch astrometry</title><style>'+style+'</style><main><small>HD 206893  &nbsp; / &nbsp; GAIA REFIT &nbsp; / &nbsp; 24 DECEMBER 2026</small>'+convert('README.md')+'<section id="methods">'+convert('METHODS.md')+'</section></main></html>'
(ROOT/'REPORT.html').write_text(html)
