"""Bind the verified 22-page paper and the orbit supplement without reflow."""
from pathlib import Path
import os,fitz
ROOT=Path(__file__).resolve().parent
STUDY=Path(os.environ.get('TAU_STUDY',ROOT.parent/'independent_validation')).resolve()
OUT=ROOT/'Tau_Ceti_Study.pdf'

def content(p):
    links=sorted((link['kind'],link.get('uri','')) for link in p.get_links())
    return p.get_text(),p.get_pixmap(dpi=110,alpha=False).digest,links

def main():
    if not __debug__:raise RuntimeError('Run Python without -O')
    toc=[];pages=[];labels=[]
    with fitz.open() as doc:
        for path,title,prefix,n in [
             (STUDY/'Tau_Ceti_DR4.pdf','Bright-star calibration and Tau Ceti','',22),
             (ROOT/'Orbit_check.pdf','Near-annual orbit and comparison stars','S',9)]:
            with fitz.open(path) as source:
                assert len(source)==len(source.get_toc())==n
                shift=len(doc)
                toc.append([1,title,shift+1])
                for i,(level,text,page) in enumerate(source.get_toc(),1):
                    assert page==i and level==1
                    toc.append([2,f'{prefix}{i}   {text}',page+shift])
                labels.append(dict(startpage=shift,prefix=prefix,firstpagenum=1,style='D'))
                pages.extend(content(page) for page in source)
                doc.insert_pdf(source)
        doc.set_page_labels(labels)
        doc.set_toc(toc,collapse=0)
        doc.set_metadata(dict(title='Tau Ceti and the calibration of bright Gaia DR4 stars',
            subject='Working paper with the 26 December 2026 supplement on orbital geometry and companion controls',
            keywords='Tau Ceti, Gaia DR4, Hipparcos, bright stars, astrometry, radial velocities'))
        output=doc.tobytes(garbage=3,deflate=True,no_new_id=True)
    with fitz.open(stream=output,filetype='pdf') as test:
        assert len(test)==len(pages)==31 and test.get_toc()==toc
        for i,p in enumerate(test):
            assert p.get_label()==(str(i+1) if i<22 else f'S{i-21}')
            assert content(p)==pages[i],i+1
        print('Verified text, images and links for',len(pages),'pages,',len(toc),'bookmarks,',
              sum(len(c[-1]) for c in pages),'external links')
    OUT.write_bytes(output)
if __name__=='__main__':main()
