"""Work around a lone 'a' in the BibTeX output from aasjournalv7.1.

The final item of forward.pass can pass the initial 'b' to reverse.pass.
Only remove a lone suffix when there is no other entry in that year. Never
alter the official style file or a year with possible citation ambiguity.
"""
from collections import Counter
from pathlib import Path
import re
import sys


def clean(s):
    years = re.findall(r"\\bibitem\[\{.*?\((\d{4})(?:\{\\natexlab\{[a-z]+\}\})?\)", s, re.S)
    if len(years) != s.count(r"\bibitem[") or not years:
        raise ValueError("Bibliography format changed. Inspect the generated labels.")
    for y, count in Counter(years).items():
        target = y + r"{\natexlab{a}}"
        if count == 1 and s.count(target) == 2:
            s = s.replace(target, y)
    return s


if __name__ == "__main__":
    path = Path(sys.argv[1])
    path.write_text(clean(path.read_text(encoding="utf-8")), encoding="utf-8")
