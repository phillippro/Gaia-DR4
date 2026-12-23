from pathlib import Path
import pandas as pd
from playwright.sync_api import sync_playwright
a=pd.read_csv('data/duo_windows.csv');x=a[(a.signal=='TIC224279805-01')&~a.below_H24_min].sort_values('n')
svg='<svg viewBox="0 0 646 90" xmlns="http://www.w3.org/2000/svg" style="width:100%;display:block">'
for r in x.itertuples():
 cx=8+(r.n-1)*15.3;color=['#dbe4e8','#58afab','#04655e'][min(r.cycles_in,2)]
 svg+=f'<rect x="{cx}" y="20" width="12.5" height="27" fill="{color}" rx="1"/>'
 if r.n in [1,5,10,15,20,25,30,35,40,42]:svg+=f'<text font-size="11" x="{cx+6}" y="61" fill="#375665" text-anchor="middle">{r.n}</text>'
svg+='<text x="7" y="12" fill="#4a6774" font-size="11">两次 TESS 凌星相隔的周期数 n</text>'
for cx,n,color in [(8,0,'#dbe4e8'),(178,1,'#58afab'),(358,2,'#04655e')]:
 dif=['未采到','采到 1 个周次','采到至少 2 个周次'][n];n1=sum(x.cycles_in.clip(upper=2)==n)
 svg+=f'<rect x="{cx}" y="73" width="10" height="10" fill="{color}"/><text font-size="12" x="{cx+15}" y="82" fill="#375665">{dif}（{n1} 个周期选项）</text>'
svg+='</svg>'
page=Path('guide_template.html').read_text().replace('<!--plot-->',svg)
Path('guide.html').write_text(page)
with sync_playwright() as p:
 import os
 b=p.chromium.launch(executable_path=os.getenv("CHROME") or None,args=['--no-sandbox'])
 a=b.new_page();a.goto(Path('guide.html').resolve().as_uri());a.emulate_media(media='print')
 print(a.evaluate('Array.from(document.querySelectorAll("section"),s=>[s.scrollHeight,s.clientHeight,Math.round(s.querySelector("footer").getBoundingClientRect().top-s.querySelector("article").getBoundingClientRect().bottom)])'))
 a.pdf(path='Gaia_Transit_Guide_CN.pdf',prefer_css_page_size=True,print_background=True)
 b.close()
