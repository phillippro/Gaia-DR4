"""Count the exact local Letter and export its abstract in readable Unicode.

Run with Python 3.9+ and TeXcount. This is a documented local estimate, not
a simulation of a journal submission system. Formula counts include one unit
per inline or displayed block in the inclusive estimate.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ARTICLE = ROOT / "source/Letter.tex"


def expand(s):
    for macro, words in [
        (r"\tauCet", "Tau Ceti"),
        (r"\gdr", "Gaia DR4"),
        (r"\oa", "OrbitalAlternative"),
        (r"\uas", "microarcseconds"),
        (r"\msunit", "m s"),
    ]:
        s = s.replace(macro + "{}", words).replace(macro, words)
    return s


def readable(s):
    s = s.replace(r"\textit{Gaia}", "Gaia").replace(r"\msunit", "m s⁻¹")
    s = s.replace(r"\tauCet", "τ Ceti").replace("{}", "")
    s = expand(s)
    for before, after in [
        (r"$90^\circ$", "90°"),
        (r"$G=4$", "G = 4"),
        (r"$G<4$", "G < 4"),
        (r"$4\le G<5$", "4 ≤ G < 5"),
        (r"$G\ge6$", "G ≥ 6"),
        (r"\%", "%"),
        ("--", "–"),
        ("~", " "),
    ]:
        s = s.replace(before, after)
    if re.search(r"[\\{}$]", s):
        raise ValueError("Extend the Unicode substitutions for the new abstract.")
    return " ".join(s.split())


def counts(pieces):
    with tempfile.TemporaryDirectory() as folder:
        for name, s in pieces.items():
            (Path(folder) / (name + ".tex")).write_text(s + "\n", encoding="utf-8")
        lines = subprocess.check_output(
            ["texcount", "-brief", *[k + ".tex" for k in pieces]], text=True, cwd=folder
        )
    keys = (
        "text",
        "headings",
        "captions_and_footnotes",
        "n_headings",
        "n_floats",
        "inline_math",
        "display_math",
    )
    pattern = r"^(\d+)\+(\d+)\+(\d+) \((\d+)/(\d+)/(\d+)/(\d+)\) File: (\w+)\.tex"
    stats = {m[-1]: dict(zip(keys, map(int, m[:-1]))) for m in re.findall(pattern, lines, re.M)}
    if stats.keys() != pieces.keys():
        raise ValueError("Unrecognized TeXcount output\n" + lines)
    return stats


def draft_mode():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draft", action="store_true",
                        help="Report an overlength working abstract without stopping the build.")
    return parser.parse_args().draft


def check_abstract_length(counts, draft):
    words = max(counts["abstract_plain_whitespace"], counts["abstract_texcount"])
    if words > 250:
        warning = f"Abstract exceeds the ApJL guideline of 250 words ({words} by local count)."
        if not draft:
            raise SystemExit(warning + " Use --draft only for a working copy.")
        print("Draft warning:", warning)


def count(draft=False):
    src = ARTICLE.read_text(encoding="utf-8")
    appfile = ARTICLE.with_name("Appendices.tex")
    appendix = appfile.read_text(encoding="utf-8")
    if src.count(r"\input{Appendices.tex}") != 1:
        raise ValueError("Check appendix placement")
    abstract = src.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0].strip()
    plain = readable(abstract)
    title = re.search(r"^\\title\{([^}]+)\}", src, re.M).group(1)
    body = src[src.index(r"\section{") : src.index(r"\begin{acknowledgments}")]
    subsections = re.findall(r"\\subsection\{(.*?)\}", body)
    # The AASTeX table note sits in a minipage ignored by TeXcount. Separate
    # it explicitly so the result cannot depend on that parser behaviour.
    note_pattern = r"\\begin\{minipage\}\{[^}]*\}\\footnotesize(.*?)\\end\{minipage\}"
    (note,) = re.findall(note_pattern, body, re.S)
    body_without_note = re.sub(note_pattern, "", body, flags=re.S)
    parts = counts(
        dict(
            title=title,
            abstract=abstract,
            main=body,
            expanded=expand(body_without_note),
            table_note=expand(note),
            appendices=expand(appendix),
        )
    )
    subtotal = sum(
        parts[tag][k]
        for tag in ("expanded", "table_note")
        for k in ("text", "headings", "captions_and_footnotes", "inline_math", "display_math")
    )
    nf = len(re.findall(r"\\begin\{figure\*?\}", body))
    nt = len(re.findall(r"\\begin\{table\*?\}", body))
    total = subtotal + parts["title"]["text"]
    if parts["main"]["n_floats"] != nf + nt:
        raise ValueError("Review the changed manuscript structure and counting scope")
    r = dict(
        source_sha256=hashlib.sha256(ARTICLE.read_bytes()).hexdigest(),
        appendix_sha256=hashlib.sha256(appfile.read_bytes()).hexdigest(),
        appendix_text=parts["appendices"]["text"],
        appendix_sections=parts["appendices"]["n_headings"],
        engine=subprocess.check_output(["texcount", "-version"], text=True).splitlines()[0],
        guidelines="https://journals.aas.org/the-astrophysical-journal-letters/",
        abstract_plain_whitespace=len(plain.split()),
        abstract_texcount=parts["abstract"]["text"],
        body_texcount_text=parts["main"]["text"],
        body_inclusive=subtotal,
        body_inclusive_plus_title=total,
        subsections_included=subsections,
        figures=nf,
        tables=nt,
        method=(
            "Main text from Section 1 through Data and software. Inclusive adds section titles, "
            "captions, footnotes, the table note and one per inline or displayed expression. "
            "Named macros and units expanded. Numerical table cells, bibliography, acknowledgments, "
            "keywords, byline, abstract and Appendices A–E are excluded. The appendices are counted separately. "
            "The title is counted separately. Counts are local estimates."
        ),
        details=parts,
    )
    (ROOT / "output").mkdir(exist_ok=True)
    (ROOT / "output/Abstract.txt").write_text(plain + "\n", encoding="utf-8")
    (ROOT / "checks/word_counts.json").write_text(json.dumps(r, indent=2) + "\n", encoding="utf-8")
    print("Abstract", len(plain.split()), "plain /", r["abstract_texcount"], "TeXcount")
    print(
        "Main", r["body_texcount_text"], "TeXcount /", subtotal, "inclusive /", total, "with title"
    )
    print("Figures", nf, "tables", nt)
    print("Appendices", r["appendix_sections"], "sections", r["appendix_text"], "TeXcount")
    if r["appendix_sections"] != 5 or parts["appendices"]["n_floats"]:
        raise SystemExit("Review appendix structure.")
    check_abstract_length(r, draft)
    if total > 3500 or nf + nt > 5:
        raise SystemExit("Review the ApJL length recommendations.")


if __name__ == "__main__":
    count(draft_mode())
