from weasyprint import HTML
from pathlib import Path
import sys,logging
logging.getLogger('weasyprint').setLevel(logging.ERROR)
d=HTML(filename=str(Path(__file__).resolve().with_name('report.html'))).render()
for i,x in enumerate(d.pages):
 tags={c.element_tag: (c.position_y, c.height) for c in x._page_box.descendants() if c.element_tag in ['main','footer'] and type(c).__name__ in ['BlockBox','AbsolutePlaceholder']}
 print(i+1,tags,flush=True)
d.write_pdf(sys.argv[1] if len(sys.argv)>1 else 'GJCC_ML_Pilot_CN.pdf')
