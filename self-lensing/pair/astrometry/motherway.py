"""Extract Table 1 RV measurements of 2M07515777+1807352 from arXiv:2601.14378v2."""

import re
import subprocess
from pathlib import Path

import pandas as pd
import requests

root = Path(__file__).resolve().parent
pdf = root / "motherway.pdf"
if not pdf.exists():
    r = requests.get("https://arxiv.org/pdf/2601.14378v2", timeout=120)
    r.raise_for_status()
    pdf.write_bytes(r.content)
source = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], text=True)
rows = re.findall(
    r"^\s*(APOGEE|NEID)\s+(24\d{5}\.\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)",
    source,
    re.MULTILINE,
)
assert len(rows) == 18
t = pd.DataFrame(
    rows, columns=["instrument", "jd", "radial_velocity", "radial_velocity_error"]
)
# Table 1 calls these timestamps JD without a time standard. Table 2's T0 is BJD.
# Preserve printed values. Subtracting 2457000 here performs no time conversion.
t["jd_minus_2457000"] = t.jd.astype(float) - 2457000
t.to_csv(root / "63082902" / "ground_rv.csv", index=False, float_format="%.6f")
