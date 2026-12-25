"""Render the Markdown report, embedding plots and the component crosswalk."""
import base64
import html
import json
from pathlib import Path

import markdown
from bs4 import BeautifulSoup

from inventory import read


def article(path):
    s = markdown.markdown(
        Path(path).read_text(), extensions=["tables", "fenced_code", "sane_lists"]
    )
    soup = BeautifulSoup(s, "html.parser")
    for tag in soup.find_all("table"):
        wrap = soup.new_tag(
            "div",
            attrs={
                "class": "scroll",
                "tabindex": "0",
                "role": "region",
                "aria-label": "Scrollable results table",
            },
        )
        tag.wrap(wrap)
    for a in soup.find_all("a", href=True):
        u = a["href"]
        if u == "REPORT.html#targets":
            a["href"] = "#targets"
        if u == "METHODS.md":
            a["href"] = "#methods"
        if u.startswith("https://"):
            a["rel"] = "noopener noreferrer"
        if u.endswith(".csv"):
            a["title"] = "Open " + u
    for im in soup.find_all("img"):
        p = Path(im["src"])
        im["src"] = "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()
        im["loading"] = "lazy"
        g = soup.new_tag(
            "a", attrs={"href": str(p), "class": "graphic", "title": "Open full resolution figure"}
        )
        im.wrap(g)
    return soup


def main():
    data = read("results/targets_plus.csv")
    assert len(data) == 140
    data.sort(
        key=lambda r: (int(r["focus"] or 99), 0 if r["followup"] == "combined" else 1, r["name"])
    )
    txt = article("REPORT.md")
    h = txt.find("h1")
    title = h.text
    h.decompose()
    p = txt.find("p")
    caption = p.text
    p.decompose()
    nav = []
    for j, tag in enumerate(txt.select("h2")):
        tag["id"] = "section" + str(j + 1)
        nav.append('<a href="#' + tag["id"] + '">' + html.escape(tag.text) + "</a>")
    groups = {
        "combined": "Combined constraints",
        "spectra": "Companion spectra",
        "imaging": "Imaging",
        "control": "Attribution check",
        "blend": "Blend or uncertain ID",
        "archive": "Archive coverage",
        "reference": "Reference velocities",
        "inventory": "Inventory only",
    }
    assert set(r["followup"] for r in data) <= groups.keys()
    meth = article("METHODS.md")
    meth.find("h1").decompose()
    pages = Path("report_layout.html").read_text()
    dct = dict(
        TITLE=html.escape(title),
        CAPTION=html.escape(caption),
        NAV="".join(nav),
        TEXT=str(txt),
        ROWS=json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c"),
        MEASUREMENTS=json.dumps(
            {
                k: read("results/" + k + ".csv")
                for k in (
                    "companion_rvs",
                    "imaging_positions",
                    "primary_rvs",
                    "gaia_transits",
                    "mass_limits",
                )
            },
            ensure_ascii=False,
            separators=(",", ":"),
        ).replace("<", r"\u003c"),
        GROUPS=json.dumps(groups, ensure_ascii=False),
        METHODS=str(meth),
    )
    for k, v in dct.items():
        mark = "@@" + k + "@@"
        assert mark in pages
        pages = pages.replace(mark, v)
    assert "@@" not in pages
    Path("REPORT.html").write_text(pages)
    print(
        len(data), "directions and controls,", len(nav), "sections,", len(pages.encode()), "bytes"
    )


if __name__ == "__main__":
    main()
