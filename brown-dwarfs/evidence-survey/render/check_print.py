"""Inspect every rendered report page and validate PDF navigation."""
from pathlib import Path
import fitz,sys,itertools
root=Path(__file__).resolve().parents[1]
dest=Path(sys.argv[1]) if len(sys.argv)>1 else None
doc=fitz.open(root/'REPORT.pdf')
assert len(doc)==37==len(doc.get_toc())
def intersection(r,s):
    u=r&s
    return u.get_area()/min(r.get_area(),s.get_area())
n=0
for i,page in enumerate(doc):
    a=page.get_text()
    assert len(a)>800 and not any(c in a for c in ('\ufffd','\0','\u25a0','nan%','None','undefined'))
    spans=[t for b in page.get_text('dict')['blocks'] for k in b.get('lines',[]) for t in k['spans'] if t['text'].strip()]
    boxes=[fitz.Rect(t['bbox']) for t in spans]
    assert all(b.x0>35 and b.x1<page.rect.x1-34 and b.y0>20 and b.y1<page.rect.y1-14 for b in boxes)
    for u,v in itertools.combinations(range(len(spans)),2):
        p,q=boxes[u],boxes[v]
        if p.intersects(q) and intersection(p,q)>.16:
            raise AssertionError((i,u,v,spans[u]['text'],spans[v]['text'],p,q))
    out=page.get_links()
    for link in out:
        if 'uri' in link:assert link['uri'].startswith('https://')
        else:
            num=link['page']
            assert (int(num) if isinstance(num,str) else num+1) in range(1,len(doc)+1)
    n+=len(out)
    if dest is not None:
        pix=page.get_pixmap(matrix=fitz.Matrix(1.4,1.4),alpha=False)
        pix.save(dest/f'page{i+1}.png')
assert n==2*(len(doc)-1)+12,n
if dest:
    # Compact QA overviews rendered from the original vector pages.
    for index,parts in enumerate([range(a,min(len(doc),a+4))for a in range(0,len(doc),4)]):
        o=fitz.open()
        p=o.new_page(width=848,height=((len(parts)+1)//2)*600)
        for j,no in enumerate(parts):
            x=(j%2)*424;y=(j//2)*600
            p.show_pdf_page(fitz.Rect(x,y,x+424,y+599),doc,no)
        p.get_pixmap().save(dest/f'sheet{index}.png')
print(len(doc),'pages',n,'links. All checks passed.')
