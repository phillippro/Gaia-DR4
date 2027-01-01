"""Pin the physical model and 16 full-data binary ensembles to the original archives."""
from pathlib import Path
import csv,io,hashlib,zipfile,sys

ROOT=Path(__file__).resolve().parents[1]
P="Gaia_BD_period_check"
C="Gaia_BD_calibration_check"
PIN={P:"cf2b2fc121b09630c31582084585645c3107071afb257e68184deb83ecc81268",
    C:"abaaedc2cb04b05ea7fffa85d5de67b9c85331e0aa3d724cea81ffcfb5b1d9dc"}
FULL={"g_testFullShort":("U","short"),"g_testFullLong":("U","long"),
    "g_slowFS":("S","short"),"g_slowFL":("S","long")}
SRC="model.py fit.cpp measurements.py newton.cpp orbit.hpp priors.py proposal.py rebound_c.c sample.py direct.py posterior.py transport.py tracks.cpp compile.sh build_newton.sh".split()
DATA="geometry transits PS1_positions PS1_tied_dates stamp_plates external_sky velocities earth".split()
FILES=["src/"+k for k in SRC]+["data/"+k+".csv"for k in DATA]+["requirements.txt","tmp/rv_proposal.npz","tables/runs.csv"]
def digest(buf):
    return hashlib.sha256(buf).hexdigest()

def source_names(name):
    return [k for k,v in FULL.items()if (v[0]=="S")== (name==C)]

def write(p,buf):
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():
        assert digest(p.read_bytes())==digest(buf),p
    else:p.write_bytes(buf)

def original(folder):
    info=[]
    for name in (C,P):
        path=folder/(name+".zip")
        assert digest(path.read_bytes())==PIN[name]
        with zipfile.ZipFile(path)as z:
            manifest=z.read(name+"/MANIFEST.sha256").decode().splitlines()
            ledger={k:v for v,k in (s.split("  ",1)for s in manifest)}
            if name==C:
                table=list(csv.DictReader(io.StringIO(z.read(name+"/tables/runs.csv").decode())))
                wanted=[v for v in table if v["name"]in FULL]
                assert len(wanted)==16
            inputs=list(FILES)if name==C else []
            for row in wanted:
                if row["name"]not in source_names(name):continue
                for tag in ("posterior","gravity"):
                    inputs.append("results/"+row["name"]+"/"+tag+"_"+row["seed"]+".npz")
            for k in inputs:
                buf=z.read(name+"/"+k)
                assert digest(buf)==ledger[k]
                target=k.replace("tables/","reference/").replace("results/","parents/")
                write(ROOT/target,buf)
                info.append(dict(archive=path.name,member=k,path=target,sha256=digest(buf)))
    assert len(info)==58
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=list(info[0]),lineterminator="\n")
    w.writeheader();w.writerows(sorted(info,key=lambda v:v["path"]))
    write(ROOT/"reference"/"inputs.csv",s.getvalue().encode())
    print("Verified input ledger",len(info),digest(s.getvalue().encode()),"original states",sum(int(r["n"])for r in wanted))

if __name__=="__main__":
    assert __debug__ and len(sys.argv)==2
    original(Path(sys.argv[1]))
