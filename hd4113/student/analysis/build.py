"""Rebuild numerical tables, text macros and figures. Use after the public fits."""
import argparse
import json
from projection import WORK
from tables import render
from evaluate import OUT, summarize
from checks import audit
import kl_tables

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--skip-plots",action="store_true")
    args=p.parse_args()
    kl_tables.verify_inputs()
    checked=audit()
    print("Checks passed",checked,flush=True)
    r=summarize()
    r["audit"]=checked
    for k,f in r["fits"].items():
        print(k,f["stats"],"P(i_C < 90)",f["probability"]["C_lt90"],flush=True)
        if f["stats"]["max_rhat"]>=1.01 or min(f["stats"]["min_bulk"],f["stats"]["min_tail"])<1000:
            raise RuntimeError("Review chains before producing the manuscript")
    (OUT/"values.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    render(write=True)
    kl_tables.render(write=True)
    if not args.skip_plots:
        import plots
        classical=WORK/"sphere/classical"
        if all((classical/f).is_file() for f in ("check.json","sky.npz")):
            plots.field()
        else:
            print("Keeping Figure 1 from the repository. Rebuilding it needs the classical ADI images.")
        plots.tracks()
        plots.poles()
    print("Paper inputs regenerated. Compile with sh paper/build.sh")


if __name__=="__main__":
    main()
