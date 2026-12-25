"""Typeset POSTDOC.md as a six-page field guide. No external font downloads."""
import os
from pathlib import Path
import re
from xml.sax.saxutils import escape, quoteattr

from paired import PAPER, SYSTEM
os.environ.setdefault("MPLCONFIGDIR", str(PAPER / "work" / "matplotlib"))
import matplotlib
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph

W,H = A4
L = 44
R = W-L
WIDTH = R-L
INK, BODY, DIM = "#122e45", "#213849", "#536779"
TEAL, LINK, LIGHT = "#006e66", "#005d93", "#edf7f5"
RULE, PALE = "#ccdae0", "#f1f5f8"
REPO = "https://github.com/phillippro/Gaia-DR4"
SOURCE = REPO + "/blob/main/hat-p-7/"
ROOT = REPO + "/tree/main/hat-p-7"
TOKEN = re.compile(r"\[([^\]]+)\]\(([^)]+)\)|`([^`]+)`|\*\*([^*]+)\*\*")
FONTS = Path(matplotlib.get_data_path()) / "fonts/ttf"
for name, font in [("Regular","DejaVuSans"), ("Bold","DejaVuSans-Bold"),
                   ("Mono","DejaVuSansMono")]:
    pdfmetrics.registerFont(TTFont(name, str(FONTS/(font+".ttf"))))
pdfmetrics.registerFontFamily("Regular", normal="Regular", bold="Bold")


def markup(line):
    pos, out = 0, []
    for m in TOKEN.finditer(line):
        out.append(escape(line[pos:m.start()]))
        label, path, code, bold = m.groups()
        if label:
            if not path.startswith("https://"):
                assert (SYSTEM/path).is_file() or path == "paper/output/pdf/HAT-P-7-postdoc.pdf", path
                path = SOURCE+path
            out.append(f'<a href={quoteattr(path)} color="{LINK}"><u>{escape(label)}</u></a>')
        elif code:
            out.append(f'<font name="Mono" color="{INK}">{escape(code)}</font>')
        else:
            out.append(f'<b>{escape(bold)}</b>')
        pos = m.end()
    out.append(escape(line[pos:]))
    return "".join(out)


def parse():
    blocks = (SYSTEM/"POSTDOC.md").read_text(encoding="utf8").strip().split("\n## ")[1:]
    assert len(blocks) == 6
    for i, block in enumerate(blocks,1):
        title, body = block.split("\n",1)
        number, title = title.split("  ",1)
        assert int(number) == i
        sections = []
        for paragraph in body.strip().split("\n\n"):
            if paragraph.startswith("```bash"):
                sections.append(("code", paragraph.splitlines()[1:-1]))
            elif paragraph.startswith("|"):
                table = [[x.strip() for x in row[1:-1].split("|")] for row in paragraph.splitlines()]
                assert all(len(row)==len(table[0]) for row in table)
                sections.append(("table",table[:1]+table[2:]))
            elif paragraph.startswith("- "):
                for point in paragraph.splitlines():
                    assert point.startswith("- ")
                    sections.append(("point", point[2:]))
            elif paragraph.startswith("### "):
                sections.append(("h", paragraph[4:]))
            elif paragraph.startswith("> "):
                sections.append(("callout", paragraph[2:]))
            else:
                sections.append(("body",paragraph))
        assert sections[-1][0] == "callout"
        yield number, title, sections


def rgb(c):
    return colors.HexColor(c)


def rect(c, x, y, width, height, color):
    c.setFillColor(rgb(color))
    c.rect(x,H-y-height,width,height,stroke=0,fill=1)


def text(c, x, y, t, font="Regular", size=10.2, color=INK, align="left"):
    c.setFillColor(rgb(color))
    c.setFont(font, size)
    draw = c.drawString if align == "left" else c.drawRightString
    draw(x, H-y, t)


def block(c, source, x, y, width, fs, lead, color=BODY, font="Regular", draw=True):
    s = ParagraphStyle("body", fontName=font, textColor=rgb(color), fontSize=fs,
                       leading=lead, spaceBefore=0, spaceAfter=0, splitLongWords=1)
    p = Paragraph(markup(source), s)
    _, h = p.wrap(width, 800)
    if c and draw:
        p.drawOn(c, x, H-y-h)
    return h


def layout(c, sections, fs):
    lead, gap = fs*1.40, fs*.70
    y = 110
    for kind, item in sections:
        if kind == "h":
            y += .55*gap
            y += block(c, item, L, y, WIDTH, fs+1.7, lead+1.6, INK, "Bold")
            y += .69*gap
        elif kind == "body":
            y += block(c, item, L, y, WIDTH, fs, lead)
            y += gap
        elif kind == "point":
            if c:
                rect(c,L+1,y+fs*.53,4,4,TEAL)
            y += block(c, item, L+13, y, WIDTH-13, fs, lead)
            y += .68*gap
        elif kind == "code":
            size = min(fs-.3, (WIDTH-23)/max(pdfmetrics.stringWidth(s,"Mono",1) for s in item))
            assert size > 8
            h = len(item)*(size*1.3)+12
            if c:
                rect(c, L, y, WIDTH, h, PALE)
                for n,ln in enumerate(item):
                    text(c,L+11,y+size+5+n*size*1.3,ln,"Mono",size,INK)
            y += h+gap
        elif kind == "table":
            widths = {2:[.315,.685],6:[.162,.258,.127,.206,.109,.138]}[len(item[0])]
            for ri,row in enumerate(item):
                size = min(fs-.45 if len(row)==2 else 8.6, 9.7)
                font, color = ("Bold","#ffffff") if not ri else ("Regular",BODY)
                hh = size*1.32
                cells = [(s,f*WIDTH) for s,f in zip(row,widths)]
                h = max(block(None, s, L, y, w-13, size, hh, color, font)
                        for s,w in cells) + 9
                if c:
                    rect(c,L,y,WIDTH,h,INK if not ri else PALE if ri%2 else "#ffffff")
                    if ri:
                        rect(c,L,y+h-.4,WIDTH,.4,RULE)
                    x = L
                    for s,w in cells:
                        block(c,s,x+6,y+4,w-13,size,hh,color,font)
                        x += w
                y += h
            y += 1.2*gap
        elif kind == "callout":
            h = block(None, item, L+13, y, WIDTH-26, fs, lead) + 18
            y = max(y+4, H-64-h)
            if c:
                rect(c,L,y,WIDTH,h,LIGHT)
                rect(c,L,y,2.7,h,TEAL)
                block(c,item,L+13,y+8,WIDTH-26,fs,lead,INK)
            y += h
    return y


def main():
    out = PAPER/"output/pdf/HAT-P-7-postdoc.pdf"
    out.parent.mkdir(parents=True,exist_ok=True)
    c = Canvas(str(out), pagesize=A4, invariant=1, pageCompression=1)
    c.setTitle("HAT-P-7  |  Postdoctoral research guide")
    c.setAuthor("HAT-P-7 research project")
    c.setSubject("A reproducibility audit, data checks and experiments for a working manuscript")
    for number, title, sections in parse():
        c.bookmarkPage("p"+number)
        c.addOutlineEntry(number+"  "+title,"p"+number,level=0,closed=False)
        text(c,L,38,"HAT-P-7     /     POSTDOCTORAL RESEARCH GUIDE","Bold",9.1,TEAL)
        text(c,R,38,"25 DEC 2026     ·     WORKING DRAFT","Regular",8.5,DIM,"right")
        rect(c,L,50,WIDTH,.75,RULE)
        text(c,L,86,title,"Bold",20.3,INK)
        assert pdfmetrics.stringWidth(title,"Bold",20.3)<WIDTH-42, title
        text(c,R,86,number,"Bold",20.3,TEAL,"right")
        fs = 10.9
        while layout(None,sections,fs) > H-59:
            fs -= .1
            if fs < 8.95:
                raise RuntimeError("Shorten page "+number)
        end = layout(c,sections,fs)
        assert end <= H-59
        rect(c,L,H-44,WIDTH,.7,RULE)
        text(c,L,H-27,"Gaia-DR4   /   hat-p-7","Bold",8.45,LINK)
        c.linkURL(ROOT,(L,22,L+125,38),relative=0,thickness=0)
        text(c,R,H-27,"RESEARCH HANDOFF       "+number+" / 06","Regular",8.45,DIM,"right")
        c.showPage()
        print(f"Page {number}  {fs:.1f} pt  {title}")
    c.save()


if __name__ == "__main__":
    main()
