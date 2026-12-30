"""Check page counts, required headings, contact details, links and fonts."""
from common import *
import fitz
def main():
    marker='\\subsection{A- Scientific Rationale}'
    preamble=(I/'ESO_header.txt').read_text().rstrip()
    for key in ('cd','pilot','monitor','guide'):
        path=D/'output'/'pdf'/(key+'.pdf')
        with fitz.open(path)as doc:
            assert len(doc)==(6 if key=='guide'else 2)
            if key=='guide':
                assert len(doc[-1].get_links())==9
            else:
                s=(S/(key+'.tex')).read_text()
                assert s[:s.index(marker)+len(marker)].rstrip()==preamble
                assert all(s.count('\\subsection{'+z+'}')==1 for z in ['A- Scientific Rationale','B- Immediate Objective','Figures','References'])
                assert not doc.metadata['author']
                t=doc[0].get_text()
                assert 'PROPOSED PROGRAMME' in t and 'Immediate Objective' in t
                assert 'References' in doc[1].get_text()
            for p in doc:
                assert abs(p.rect.width-595.276)<.1 and abs(p.rect.height-841.89)<.1
                blocks=[b for b in p.get_text('blocks') if b[-1]==0]
                assert all(36.<b[0] and b[2]<559 and 22.<b[1] and b[3]<(818 if key=='guide' else 800.) for b in blocks)
                assert all(bad not in p.get_text()for bad in ['ffeng','/Users/','Lorem ipsum','Undefined','\ufffd','TODO'])
                assert len(p.get_text().split())>100
                assert len(p.get_fonts())>0
            print(path.name,len(doc),'pages OK')
if __name__=='__main__':main()
