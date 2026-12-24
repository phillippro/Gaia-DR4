"""Render the Markdown working paper to ReportLab PDF and editable article TeX."""
from pathlib import Path
from html import escape
import re
import argparse

ROOT = Path(__file__).resolve().parent
TMP = ROOT / "tmp/pdfs"
DEST = ROOT / "output/pdf"
INK, SLATE, MUTED, TEAL, LINE, FILL = (
    "#102D41",
    "#405A6A",
    "#566F7C",
    "#006D61",
    "#CBDCE2",
    "#F0F6F7",
)
LINK = re.compile(r"\[([^\]]+)\]\((https?://[^)]+)\)")
REF = re.compile(r"^\[(\d+)\]\s+(.*)")
IMAGE = re.compile(r"!\[(.+)\]\((figures/[\w.-]+)\)")
HEADING = re.compile(r"^(\d+(?:\.\d+)?|Appendix [ABCDE])\s+(.+)")


def sections():
    s = (ROOT / "manuscript.md").read_text(encoding="utf-8")
    parts = re.split(r"<!-- page \d+ \| (.*?) -->\n+", s)[1:]
    for head, body in zip(parts[::2], parts[1::2]):
        blocks = []
        for row in body.strip().split("\n\n"):
            if row.startswith("# "):
                kind, value = "title", row[2:]
            elif row.startswith("## "):
                kind, value = "section", row[3:]
            elif row.startswith("### "):
                kind, value = "sub", row[4:]
            elif row.startswith("> "):
                kind, value = "subtitle", row[2:]
            elif row.startswith("!["):
                kind, value = "figure", IMAGE.fullmatch(row).groups()
            elif row.startswith("$$"):
                kind, value = "math", row[2:-2].strip()
            elif row.startswith("|"):
                kind = "table"
                value = [
                    [s.strip() for s in r.strip("|").split("|")]
                    for j, r in enumerate(row.splitlines())
                    if j != 1
                ]
                if any(len(r) != len(value[0]) for r in value):
                    raise ValueError("inconsistent table")
            elif row.startswith("*Table "):
                kind, value = "caption", row[1:-1]
            elif REF.match(row):
                kind, value = "reference", REF.match(row).groups()
            elif row.startswith("**"):
                kind, value = "abstract", row
            else:
                kind, value = "text", row
            blocks.append((kind, value))
        yield head, blocks


def setup():
    import matplotlib

    matplotlib.rcParams["text.color"] = INK
    from matplotlib.mathtext import math_to_image
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont

    folder = Path(matplotlib.get_data_path()) / "fonts/ttf"
    for name, src in [
        ("Paper", "DejaVuSerif"),
        ("Strong", "DejaVuSans-Bold"),
        ("Sans", "DejaVuSans"),
        ("PaperBold", "DejaVuSerif-Bold"),
    ]:
        pdfmetrics.registerFont(TTFont(name, str(folder / (src + ".ttf"))))
    for n, (_, blocks) in enumerate(sections()):
        for j, (kind, expr) in enumerate(blocks):
            if kind == "math":
                path = TMP / f"math{n+1}_{j}.png"
                math_to_image(
                    "$" + expr.replace(r"^\mathsf{T}", r"^{\mathsf{T}}") + "$",
                    str(path),
                    dpi=330,
                    format="png",
                )


def rich(s):
    s = escape(s, quote=False)
    s = LINK.sub(lambda m: '<link href="' + m[2] + '" color="' + TEAL + '">' + m[1] + "</link>", s)
    s = re.sub(
        r"\*\*(.+?)\*\*\s+",
        lambda m: f'<font name="Strong" color="{TEAL}">{m[1]}</font> &#160; ',
        s,
    )
    return s


def layout(page, blocks, scale, paint=None):
    from PIL import Image

    # Hash image pixels, so ReportLab's PDF resource names are independent
    # of the absolute directory in which this source tree was unpacked.
    from reportlab.lib.utils import ImageReader
    from reportlab.platypus import Paragraph
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.colors import HexColor
    from reportlab.lib.pagesizes import A4
    from reportlab.pdfbase.pdfmetrics import stringWidth

    W, H = A4
    L = 44.5
    R = W - L
    span = R - L
    y = H - 62
    c = paint
    body = 10.25 * scale
    line = 14.05 * scale

    def para(content, font, sz, lead, color=INK, after=7.0, x=L, width=span):
        nonlocal y
        style = ParagraphStyle(
            "entry",
            fontName=font,
            fontSize=sz,
            leading=lead,
            textColor=HexColor(color),
            allowWidows=1,
            allowOrphans=1,
            splitLongWords=False,
            spaceAfter=0,
        )
        pp = Paragraph(content, style)
        w, h = pp.wrap(width, 900)
        if c:
            pp.drawOn(c, x, y - h)
        y -= h + after * scale

    def label(x, pos, s, font, size, col, align="left"):
        if not c:
            return
        length = stringWidth(s, font, size)
        x -= length if align == "right" else 0.0
        if x < L - 1.0 or x + length > R + 1.0:
            raise ValueError("line outside text frame " + s)
        c.setFont(font, size)
        c.setFillColor(HexColor(col))
        c.drawString(x, pos, s)

    for j, (kind, v) in enumerate(blocks):
        if kind == "title":
            s = v.replace("in Gaia DR4", "in<br/>Gaia DR4")
            para(s, "PaperBold", 22.8, 28.3, after=7)
        elif kind == "subtitle":
            para(rich(v), "Sans", 11.9, 15.5, TEAL, after=10)
        elif kind == "section":
            m = HEADING.match(v)
            if m:
                s = (
                    '<font name="Strong" color="'
                    + TEAL
                    + '">'
                    + m[1]
                    + "</font>&#160;&#160;"
                    + rich(m[2])
                )
            else:
                s = rich(v)
            para(s, "PaperBold", 17.6 * min(scale, 1.0), 22 * min(scale, 1.0), after=12)
        elif kind == "sub":
            if j:
                y -= 3.3 * scale
            para(rich(v), "Strong", 11.25 * scale, 14.0 * scale, TEAL, after=4)
        elif kind == "text":
            para(rich(v), "Paper", body, line, after=7.5)
        elif kind == "abstract":
            para(rich(v), "Paper", body, line, after=5)
        elif kind == "reference":
            number, content = v
            label(L, y - 8.2 * scale, "[" + number + "]", "Strong", 8.3 * scale, SLATE)
            para(
                rich(content),
                "Sans",
                9.0 * scale,
                11.85 * scale,
                after=4.2,
                x=L + 26,
                width=span - 26,
            )
        elif kind == "math":
            path = TMP / f"math{page}_{j}.png"
            with Image.open(path) as im:
                wi, hi = im.size
            w = min(span, wi * 72 / 330 * 1.17 * scale)
            h = w * hi / wi
            if c:
                c.drawImage(
                    ImageReader(str(path)), L + (span - w) / 2, y - h - 1, w, h, mask="auto"
                )
            y -= h + 9
        elif kind == "figure":
            caption, image = v
            with Image.open(ROOT / image) as im:
                wi, hi = im.size
            w = span * min(scale, 1.0)
            h = w * hi / wi
            if c:
                c.drawImage(
                    ImageReader(str(ROOT / image)), L + (span - w) / 2, y - h - 1, w, h, mask="auto"
                )
            y -= h + 6
            t, s = (
                caption.split(". ", 1)
                if not caption.startswith("Fig.")
                else caption[5:].split(". ", 1)
            )
            para(
                f'<font name="Strong" color="{TEAL}">Fig. {t}.</font> ' + rich(s),
                "Sans",
                8.85 * scale,
                11.75 * scale,
                SLATE,
                after=10.0,
            )
        elif kind == "caption":
            t, s = v.split(". ", 1)
            para(
                f'<font name="Strong" color="{TEAL}">{t}.</font> ' + rich(s),
                "Sans",
                8.85 * scale,
                11.75 * scale,
                SLATE,
                after=10.0,
            )
        elif kind == "table":
            font = 9.1 * scale

            def widths(sz):
                return [
                    max(
                        stringWidth(x, "Strong" if not i else "Sans", sz) for i, x in enumerate(col)
                    )
                    + 13.0
                    for col in zip(*v)
                ]

            while sum(widths(font)) > span:
                font -= 0.08
            if font < 7.8:
                raise ValueError("table too wide")
            widths = widths(font)
            pad = (span - sum(widths)) / len(widths)
            widths = [w + pad for w in widths]
            y -= 3
            rh = 19.5 * scale
            for i, row in enumerate(v):
                if c:
                    c.setFillColor(HexColor(INK if i == 0 else FILL if i % 2 else "#FFFFFF"))
                    c.rect(L, y - rh, span, rh, stroke=0, fill=1)
                x = L
                for col, (s, w) in enumerate(zip(row, widths)):
                    right = col > 0 and len(v[0]) != 3
                    label(
                        x + w - 6 if right else x + 6,
                        y - rh * 0.5 - font * 0.35,
                        s,
                        "Strong" if not i else "Sans",
                        font,
                        "#FFFFFF" if not i else INK,
                        "right" if right else "left",
                    )
                    x += w
                y -= rh
            if c:
                c.setStrokeColor(HexColor(LINE))
                c.setLineWidth(0.65)
                c.line(L, y, R, y)
            y -= 6.0
    return y


def pdf():
    from reportlab.pdfgen.canvas import Canvas
    from reportlab.lib.colors import HexColor
    from reportlab.lib.pagesizes import A4

    setup()
    W, H = A4
    L = 44.5
    R = W - L
    pages = list(sections())
    c = Canvas(str(DEST / "HD41004_paper.pdf"), pagesize=A4, pageCompression=1, invariant=1)
    c.setTitle(pages[0][1][0][1])
    c.setAuthor("Research working draft")
    c.setSubject("Conditional orbital inference with blended Gaia DR4 astrometry")
    for pg, (name, blocks) in enumerate(pages, 1):
        scale = 1.035
        while layout(pg, blocks, scale) < 50 and scale > 0.89:
            scale -= 0.005
        if scale < 0.91:
            raise ValueError("shorten page " + str(pg))
        c.bookmarkPage(f"p{pg}")
        c.addOutlineEntry(name, f"p{pg}", 0, False)
        c.setFont("Strong", 8.7)
        c.setFillColor(HexColor(TEAL))
        c.drawString(L, H - 35, "HD 41004   /   GAIA DR4")
        c.setFont("Sans", 8.6)
        c.setFillColor(HexColor(SLATE))
        c.drawRightString(R, H - 35, name.upper())
        c.setStrokeColor(HexColor(LINE))
        c.setLineWidth(0.75)
        c.line(L, H - 44, R, H - 44)
        c.setLineWidth(2.0)
        c.setStrokeColor(HexColor(TEAL))
        c.line(L, H - 44, L + 44, H - 44)
        end = layout(pg, blocks, scale, c)
        c.setLineWidth(0.7)
        c.setStrokeColor(HexColor(LINE))
        c.line(L, 42, R, 42)
        c.setFont("Sans", 8.25)
        c.setFillColor(HexColor(MUTED))
        c.drawString(L, 25, "Working draft for scientific review     /     24 December 2026")
        c.setFont("Strong", 8.7)
        c.setFillColor(HexColor(INK))
        c.drawRightString(R, 25, f"{pg:02d}   /   {len(pages)}")
        print(pg, name, "text scale", round(scale, 3), "bottom", round(end, 1), flush=True)
        c.showPage()
    c.save()


def latex_text(v):
    subst = {
        "%": r"\%",
        "&": r"\&",
        "_": r"\_",
        "#": r"\#",
        "−": r"\ensuremath{-}",
        "±": r"\ensuremath{\pm}",
        "≤": r"\ensuremath{\leq}",
        "≥": r"\ensuremath{\geq}",
        "°": r"\ensuremath{^\circ}",
        "×": r"\ensuremath{\times}",
        "ϖ": r"\ensuremath{\varpi}",
        "’": "'",
        "–": "--",
    }
    parts = []
    f = lambda t: "".join(subst.get(c, c) for c in t)
    cursor = 0
    for m in LINK.finditer(v):
        parts.append(f(v[cursor : m.start()]))
        parts.append(r"\href{" + m[2].replace("%", r"\%") + "}{" + f(m[1]) + "}")
        cursor = m.end()
    parts.append(f(v[cursor:]))
    return re.sub(r"\*\*(.+?)\*\*\s+", lambda m: r"\textbf{" + m[1] + r"}\enspace ", "".join(parts))


def tex():
    out = [
        r"""% Editable working draft, compiled with pdflatex. Author details intentionally omitted.
% The Markdown master can regenerate this file. Save edits separately before regenerating.
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage[margin=21mm]{geometry}
\usepackage{amsmath,amssymb,graphicx,booktabs,caption,microtype,xcolor}
\usepackage{newtxtext}
\definecolor{sea}{HTML}{006D61}
\usepackage[colorlinks=true,urlcolor=sea,linkcolor=sea]{hyperref}
\setlength{\parskip}{4pt plus 1pt}
\setlength{\intextsep}{8pt plus 1pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{1.5em}
\captionsetup{font=small,labelfont=bf}
\renewcommand{\figurename}{Fig.}
\raggedbottom
\begin{document}"""
    ]
    for page, (_, blocks) in enumerate(sections(), 1):
        if page > 1:
            out.append(r"\clearpage")
        for i, (kind, v) in enumerate(blocks):
            if kind == "title":
                title = latex_text(v).replace("in Gaia DR4", r"in\\Gaia DR4")
                out.append(r"\begin{center}{\LARGE\bfseries " + title + r"\par}")
            elif kind == "subtitle":
                out.append(
                    r"{\large "
                    + latex_text(v)
                    + r"\par}\medskip Working draft for scientific review, 24 December 2026\end{center}"
                )
            elif kind in ("section", "sub"):
                cmd = r"\section*" if kind == "section" or v.startswith("1  ") else r"\subsection*"
                out.append(cmd + "{" + latex_text(v).replace("   ", r"\quad ") + "}")
                if v == "References":
                    out.append(r"\setlength{\parskip}{1.5pt}")
            elif kind in ("text", "abstract"):
                out.append(latex_text(v))
            elif kind == "math":
                out.append("\\[\n" + v.replace(r"^\mathsf{T}", r"^{\mathsf{T}}") + "\n\\]")
            elif kind == "figure":
                caption, path = v
                caption = caption[5:].split(". ", 1)[1]
                out.append(
                    r"\begin{figure}[!htbp]\centering"
                    + "\n"
                    + r"\includegraphics[width=.99\linewidth]{"
                    + path
                    + "}\n"
                    + r"\caption{"
                    + latex_text(caption)
                    + "}\n"
                    + r"\end{figure}"
                )
            elif kind == "table":
                cap = blocks[i + 1][1].split(". ", 1)[1]
                cols = "lll" if len(v[0]) == 3 else "l" + "r" * (len(v[0]) - 1)
                lines = [
                    r"\begin{table}[!htbp]\centering\small",
                    r"\caption{" + latex_text(cap) + "}",
                    r"\begin{tabular}{@{}" + cols + r"@{}}\toprule",
                ]
                for j, row in enumerate(v):
                    lines.append(
                        " & ".join(latex_text(s) for s in row)
                        + r" \\"
                        + (r" \midrule" if j == 0 else "")
                    )
                out.append("\n".join(lines + [r"\bottomrule\end{tabular}\end{table}"]))
            elif kind == "reference":
                num, s = v
                out.append(
                    r"{\small\hangindent=2.6em\noindent\makebox[2.6em][l]{["
                    + num
                    + "]}"
                    + latex_text(s)
                    + r"\par}"
                )
    (ROOT / "manuscript.tex").write_text(
        "\n\n".join(out + [r"\end{document}"]) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--tex-only", action="store_true")
    opts = parser.parse_args()
    TMP.mkdir(parents=True, exist_ok=True)
    DEST.mkdir(parents=True, exist_ok=True)
    tex()
    if not opts.tex_only:
        pdf()
