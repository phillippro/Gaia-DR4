"""Render a self-contained reading copy and check the underlying numeric tables."""
from pathlib import Path
import csv
import re
import base64
import os
from urllib.parse import urlsplit
import markdown
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
STYLES = """
:root{--ink:#112f46;--teal:#006c67;--rule:#cfdddd;--muted:#405d70}
*{box-sizing:border-box}
body{margin:0;background:#fafbf9;color:var(--ink);font:17px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif}
main,header div,footer{max-width:1040px;margin:auto;padding:0 36px}
header{background:#142f46;color:white;padding:40px 0 28px}
header p{font-size:.8rem;letter-spacing:.10em;color:#a2e0da;text-transform:uppercase;margin-top:0}
h1,h2{font-family:Georgia,serif;line-height:1.15;font-weight:500;letter-spacing:-.025em}
h1{max-width:29ch;font-size:clamp(2.15rem,5.4vw,3.2rem);margin:.3rem 0 .55rem}
h2{font-size:1.8rem;padding-top:1.5rem;border-top:1px solid var(--rule);margin:2.2rem 0 .8rem}
h3{font-size:1.18rem;margin-top:2rem}
main{padding-top:18px;padding-bottom:30px}
main>p,ol,ul{max-width:82ch}
main>p:first-of-type{font:1.25rem/1.55 Georgia,serif;border-left:4px solid var(--teal);padding-left:1rem;max-width:none}
main>p:nth-of-type(2){background:#e7f3f0;border-radius:6px;padding:14px 19px;max-width:none}
li{margin:.65rem 0}
a{color:var(--teal);text-underline-offset:3px;text-decoration-thickness:1px}
a:hover,a:focus{color:#ae441b}
.scroll{overflow-x:auto;margin:1.4rem 0}
table{font-variant-numeric:tabular-nums;border-collapse:collapse;width:100%;background:white;font-size: .94rem}
th,td{padding: .62rem .85rem;text-align:right;border-bottom:1px solid var(--rule)}
th{background:#e9f1ef;color:#234e57;font-size:.9rem}
th:first-child,td:first-child{text-align:left;min-width:14rem}
td:not(:first-child){white-space:nowrap}
main>.scroll:first-of-type tbody tr:nth-child(3){background:#e5f4f0}
img{width:100%;height:auto;display:block}
figure{margin:2rem 0;border:1px solid var(--rule);background:#fff}
footer{padding:18px 36px 40px;border-top:1px solid var(--rule);font-size:.9rem;color:var(--muted)}
@media(max-width:650px){body{font-size:16px}main,header div,footer{padding-left:18px;padding-right:18px}header{padding:23px 0 16px}td,th{padding:.47rem .5rem}figure{overflow:auto}img{min-width:740px}}
@media print{header{background:white;color:var(--ink);padding:0}header p{color:var(--ink)}body{font-size:10pt;background:white}main,header div,footer{padding:0}h1{font-size:20pt}h2{font-size:16pt;margin-top:1rem}h2,h3{break-after:avoid}figure,.scroll{break-inside:avoid}td,th{font-size:9pt;padding:.4em}a{color:inherit}}
"""


def rows(stem):
    with open(stem + ".csv", newline="") as f:
        return list(csv.DictReader(f))


def check(doc):
    t = rows("epsilon_indi_tests")
    assert len(t) == 414 and len(rows("epsilon_indi_near_100d")) == 570
    assert len(rows("naco_predictions")) == 50
    tables = doc.find_all("table")
    assert len(tables) == 2
    h = ["Ba", "Bb"]
    r100 = [r for r in t if float(r["period_d"]) == 100.0]
    assert max(abs(float(r["edge_chi2_nonlinear"]) - 13.276704) for r in r100) < 0.013
    labels = [
        "Gaia",
        "images",
        "Gaia and published NACO",
        "joint",
        "omit star A",
        "omit NACO",
        "season",
        "shared calibration",
        "double image errors",
    ]
    assert len(tables[0].tbody.find_all("tr")) == len(labels)
    for label, tr in zip(labels, tables[0].tbody.find_all("tr")):
        for k, cell in zip(h, tr.find_all("td")[1:]):
            if label == "season":
                x = [
                    float(r["upper_mj"])
                    for r in r100
                    if r["host"] == k and r["model"].startswith("omit NACO 2")
                ]
                assert len(x) == 10
                val = "%.2f–%.2f" % (min(x), max(x))
            else:
                (match,) = [r for r in r100 if r["host"] == k and r["model"] == label]
                val = "%.2f" % float(match["upper_mj"])
            assert cell.get_text(strip=True) == val, (label, k, val, cell.text)
    d = rows("blind_trials")
    assert len(d) == 96
    for r in d:
        assert sum(int(r[x]) for x in ["recovered", "wrong_host", "alias", "below"]) == 4096
        assert int(r["recovered"]) / 4096 == float(r["recovery"])
        assert int(r["false_alarms"]) / 4096 == float(r["fp_rate"])
        assert float(r["lo95"]) - 1.0e-10 <= float(r["recovery"]) <= float(r["hi95"]) + 1.0e-10
    kinds = list(dict.fromkeys(r["noise"] for r in d))
    assert len(kinds) == len(tables[1].tbody.find_all("tr")) == 4
    for k, tr in zip(kinds, tables[1].tbody.find_all("tr")):
        v = [
            r
            for r in d
            if r["noise"] == k and r["rule"] == "gaussian" and float(r["period_d"]) == 100
        ]
        assert len(set(r["false_alarms"] for r in v)) == 1
        vals = [
            "%.2f%%" % (100 * float(v[0]["fp_rate"])) if int(v[0]["false_alarms"]) else "0/4,096"
        ]
        for mass in [1.0, 2.0]:
            rec = [r for r in v if float(r["mass_mj"]) == mass]
            assert [r["host"] for r in rec] == h
            vals.append(" / ".join("%.1f%%" % (100 * float(r["recovery"])) for r in rec))
        assert vals == [c.get_text(strip=True) for c in tr.find_all("td")[1:]], (k, vals, tr)
    assert len(rows("imaging_scatter")) == 8
    raw = next(r for r in rows("naco_timing") if r["clock"] == "mid_year")
    assert int(raw["n_folds"]) == 10 and abs(float(raw["polar_ratio"]) - 0.504) < 0.0005
    for k, n, value in [
        ("polar_chi2_separation", 2, 17.35),
        ("polar_chi2_pa", 2, 11.35),
        ("polar_sigma_period_yr", 5, 0.00762),
        ("polar_sigma_a_mas", 2, 0.41),
        ("polar_sigma_e", 6, 0.000634),
    ]:
        assert round(float(raw[k]), n) == value
    for host in h:
        masses = {r["model"]: float(r["upper_mj"]) for r in r100 if r["host"] == host}
        assert abs(masses["Gaia and published NACO"] / masses["joint"] - 1) < 0.03
    surv = next(
        r
        for r in rows("survey_sensitivity")
        if float(r["period_d"]) == 100 and float(r["mass_mj"]) == 1
    )
    assert int(surv["recovered"]) == 11 and int(surv["nonzero"]) == 1


def build():
    html = markdown.markdown(Path("README.md").read_text(), extensions=["tables", "sane_lists"])
    doc = BeautifulSoup(html, "html.parser")
    check(doc)
    title = doc.h1.get_text()
    heading = doc.h1.extract()
    lead = doc.p.extract()
    for item in doc.find_all("table"):
        item.wrap(
            doc.new_tag(
                "div",
                attrs={
                    "class": "scroll",
                    "role": "region",
                    "aria-label": "Numerical results",
                    "tabindex": "0",
                },
            )
        )
    fig = doc.find("img")
    p = Path(fig["src"])
    fig["src"] = "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()
    fig.parent.name = "figure"
    fig.wrap(doc.new_tag("a", href=str(p), title="Open full-resolution figure"))
    for a in doc.select("a[href]"):
        u = urlsplit(a["href"])
        if u.scheme:
            assert u.scheme == "https"
        else:
            assert Path(u.path).is_file(), a["href"]
    for u in re.findall(r"\]\(([^\s)]+)\)", Path("REPRODUCE.md").read_text()):
        assert Path(urlsplit(u).path).is_file(), u
    out = f"""<!DOCTYPE html><html lang="en"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title><style>{STYLES}</style></head><body>
<header><div>{lead}{heading}</div></header>
<main>{doc}</main>
<footer>The figure is embedded. Keep the adjacent tables and scripts with this page to open the supporting calculations.</footer></body></html>"""
    Path("REPORT.html").write_text(out)
    print("Checked the result tables, links and embedded illustration.")


if __name__ == "__main__":
    build()
