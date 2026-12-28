"""Rebuild our working copy of the Bonomo et al. (2025) CC BY 4.0 public tables.
Run from package directory. Requires PyMuPDF and pdftotext on PATH.
The four alias-linked orbits retain their Table 6 host masses.
"""
from pathlib import Path
import csv, re, fitz, subprocess, hashlib, sys
from collections import Counter

pdf = Path(sys.argv[1])
if (
    hashlib.sha256(pdf.read_bytes()).hexdigest()
    != "8de8055a851cba1ff2ae06138339511458d04bdac1072d178c1087edbe0e4b0e"
):
    raise ValueError("Use Zenodo 15855983 Additional_Tables_Zenodo.pdf")
Path("data").mkdir(exist_ok=True)


def write(name, rs):
    with open("data/" + name + ".csv", "w") as h:
        f = csv.DictWriter(h, fieldnames=list(rs[0]))
        f.writeheader()
        f.writerows(rs)


s = (
    subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"])
    .decode("utf-8")
    .split("Table 3. Stars of")[1]
    .split("Notes.")[0]
)
stars = {}
for line in s.splitlines():
    if not re.search(r"(CLS|AAT|HARPS)\*?$", line.strip()):
        continue
    r = line.split()
    n = next(k for k, g in enumerate(r) if re.match(r"^\d[.]\d", g))
    h = "".join(r[:n])
    a = r[-1]
    best = re.search(r"([A-Z]+)\*", a).group(1) if "+" in a else a
    assert h not in stars, h
    stars[h] = dict(host=h, Ms3=float(r[n]), cat=r[-3], surveys=a, best=best)
assert len(stars) == 1167
write("b3", list(stars.values()))
print("total stars", Counter((v["best"], v["cat"]) for k, v in stars.items()))
p = fitz.open(pdf)
rs = []
for i in (21, 22, 23):
    w = p[i].get_text("words")
    idx = [
        k
        for k, v in enumerate(w)
        if 93 < v[0] < 95 and v[1] > (661 if i == 21 else 80) and v[4] in ("HD", "HIP", '"')
    ]
    assert len(idx) == {21: 10, 22: 70, 23: 63}[i]
    for j, k in enumerate(idx):
        line = w[k : idx[j + 1] if j < len(idx) - 1 else None]
        b = [v for v in line if abs(v[1] - w[k][1]) < 3.5]
        if line[0][4] != '"':
            h = "".join(q[4] for q in b if q[0] < 139)
        cat = "".join(q[4] for q in b if 139 <= q[0] < 194)

        def number(a, z):
            t = [q[4] for q in b if a <= q[0] < z]
            return float(re.match(r"^([0-9.]+)", t[0]).group(1))

        try:
            key = {"HD19994": "GJ128", "HD60532": "GJ279", "HD160691": "GJ691"}.get(h, h)
            d = dict(
                **stars[key],
                host6=h,
                pl=cat,
                mp=number(194, 250),
                a=number(250, 300),
                Ms6=number(300, 349),
                true=int(any("∗" in q[4] for q in b if 194 <= q[0] < 250)),
                page=i + 1
            )
            assert 0.1 < d["mp"] < 60 and 0.6 <= d["a"] <= 14 and 0.4 <= d["Ms6"] < 2
            assert cat.endswith(tuple("bcdefgh"))
        except Exception as e:
            print(e, h, " ".join("%s=%s" % (round(v[0]), v[4]) for v in b))
            raise
        rs.append(d)
assert len(rs) == 143 and len(set(j["pl"] for j in rs)) == 143
assert all(j["Ms6"] == j["Ms3"] or j["host6"] == "HD160691" for j in rs)
print("Tables 3 and 6:", len(stars), len(rs))
write("b6", rs)
