import fitz
from PIL import Image
d=fitz.open('HAT-P-7_Postdoc_EN.pdf')
sheet=Image.new('RGB',(5*210,4*300),'#aaa')
for i,p in enumerate(d):
 b=p.get_text('blocks');print(i+1,len(b),int(max((a[3] for a in b if a[1]<790),default=0)),b[-1][4][:16])
 pix=p.get_pixmap(matrix=fitz.Matrix(.345,.345));sheet.paste(Image.frombytes('RGB',(pix.width,pix.height),pix.samples),(i%5*210,i//5*300))
sheet.save('check_en.png')
