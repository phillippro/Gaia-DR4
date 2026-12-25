"""Check the current draft and postdoc PDFs. Requires PyMuPDF for inspection."""
from pathlib import Path
from urllib.parse import unquote
import re

import fitz
from paired import PAPER, SYSTEM

BASE = "https://github.com/phillippro/Gaia-DR4/blob/main/hat-p-7/"
LOCAL = re.compile(br"/Users/|/private/|/home/|/scratch/|/lustre/|\.pi\.sjtu\.edu\.cn|@example\.invalid")


def check(path, pages=None):
    with fitz.open(path) as doc:
        if doc.is_encrypted or doc.needs_pass or not doc.page_count:
            raise ValueError("Missing or unreadable PDF content")
        if pages is not None and doc.page_count != pages:
            raise ValueError("Check pagination in " + path.name)
        for i in range(1,doc.xref_length()):
            if LOCAL.search(doc.xref_object(i).encode()) or LOCAL.search(doc.xref_stream(i) or b""):
                raise ValueError(f"Local identifier in {path.name} object {i}")
        text, urls = [], set()
        for page in doc:
            words = page.get_text()
            if ("??" in words or "\ufffd" in words) and pages:
                raise ValueError(f"Check cross-references or text on {path.name}, p. {page.number+1}")
            if pages:
                if not words.strip():
                    raise ValueError("Empty page in " + path.name)
                safe = fitz.Rect(10,10,page.rect.width-10,page.rect.height-10)
                for b in page.get_text("blocks"):
                    if b[6] == 0 and not safe.contains(fitz.Rect(b[:4])):
                        raise ValueError(f"Text outside margins in {path.name}, p. {page.number+1}")
            text.append(words)
            for link in page.get_links():
                url = link.get("uri","")
                if url.startswith(BASE):
                    target = (SYSTEM / unquote(url[len(BASE):])).resolve()
                    if SYSTEM.resolve() not in target.parents or not target.is_file():
                        raise ValueError("Missing guide target " + url)
                if url:
                    urls.add(url)
        return " ".join(" ".join(text).split()), urls


def main():
    output = PAPER/"output/pdf"
    draft, links = check(output/"HAT-P-7-draft.pdf", 10)
    guide, _ = check(output/"HAT-P-7-postdoc.pdf", 6)
    for p in sorted((PAPER/"figures").glob("*.pdf")):
        check(p)
    bib = (PAPER/"references.bib").read_text(encoding="utf8")
    doi = set(re.findall(r"doi\s*=\s*\{([^}]+)\}", bib))
    linked = {s.split("doi.org/")[1] for s in links if "doi.org/" in s}
    if linked != doi or len(doi) != bib.count("@article{"):
        raise ValueError(f"Check bibliography links {linked ^ doi}")
    for key in ("32/58", "39/69", "0/28", "27.08", "31.25", "67.04", "107.45", "OpenAI Codex"):
        if key not in draft:
            raise ValueError(f"Check draft for {key}")
    for key in ("480 matched pairs", "12 passing tests", "427 independent pairs", "297.772778"):
        if key not in guide:
            raise ValueError(f"Check handoff for {key}")
    print(f"Checked 10 manuscript pages, six guide pages, {len(doi)} DOI targets, local links and figures.")


if __name__ == "__main__":
    main()
