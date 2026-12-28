"""Numerical derivative of Bonomo et al., Table 3. CC BY 4.0. Requires pdftotext."""
from pathlib import Path
import csv,sys,subprocess,hashlib,re

if __name__=="__main__":
    pdf=Path(sys.argv[1])
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()=="8de8055a851cba1ff2ae06138339511458d04bdac1072d178c1087edbe0e4b0e"
    txt=subprocess.check_output(["pdftotext","-layout",str(pdf),"-"]).decode('utf8')
    tab=txt.split("Table 3. Stars of")[1].split("Notes.")[0]
    targets=[]
    for line in tab.splitlines():
        if not re.search(r"(CLS|AAT|HARPS)\*?$",line.strip()):continue
        cells=line.replace("−","-").split()
        j=next(k for k,v in enumerate(cells) if re.match(r"^\d\.\d",v))
        h="".join(cells[:j])
        survey=cells[-1]
        best=re.search(r"([A-Z]+)\*",survey).group(1) if "+" in survey else survey
        targets.append(dict(host=h,Ms3=float(cells[j]),cat=cells[-3],surveys=survey,
                            best=best,feh=float(cells[j+1]),CJ05=cells[-2]))
    assert len(targets)==len({r['host'] for r in targets})==1167
    with open(sys.argv[2],"w",newline="") as f:
        w=csv.DictWriter(f,list(targets[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(targets)
