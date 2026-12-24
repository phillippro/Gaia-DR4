"""Reproduce catalogue checks. Optional stages require separate scan and velocity files."""
import argparse
from pathlib import Path
import verify_inputs
import catalog
import field_fit

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=catalog.OUT)
    p.add_argument('--offline',action='store_true',help='Verify the 28 cached tables')
    p.add_argument('--hip',type=Path,help='Local HD10700_hip2.abs. Also requires validation/work/astro.csv')
    p.add_argument('--rv',type=Path,help='Optional September 2026 all-source RV workspace')
    p.add_argument('--rv-out',type=Path,default=catalog.WORK/'rv_long')
    a=p.parse_args()
    print('Archive checks',len(verify_inputs.fetch(a.offline)),flush=True)
    catalog.target(a.out)
    stars=catalog.field(a.out)
    print(stars.groupby(['subset','status']).size(),flush=True)
    field_fit.analyze(a.out)
    if a.hip:
        import windows
        import response
        windows.run(a.hip,a.out)
        response.simulated(a.out,response.responses(a.hip,a.out))
    if a.rv:
        import local_rv
        import shared
        if not (a.out/'window_matrices.tsv').exists():
            raise FileNotFoundError('Supply --hip to generate the physical response for a new output directory.')
        local_rv.screen(a.rv,a.rv_out)
        shared.compare_joint(a.rv,a.out,a.rv_out)
    import plot
    if (a.out/'orbit_response.tsv').exists():
        plot.base(a.out)
    if a.rv: plot.joint(a.rv_out)

if __name__=='__main__': run()
