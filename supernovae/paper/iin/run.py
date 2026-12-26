"""Rebuild all reported numerical results, then the figures."""
import photometry, bounds, rp, rvs, figures
from pathlib import Path
for p in ['figures','results']:
    Path(p).mkdir(exist_ok=True)
for module in [photometry,bounds,rp,rvs,figures]:
    module.main()
