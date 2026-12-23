import requests
from pathlib import Path
p=Path(__file__).parent
u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
r=requests.get(u,params={'-source':'J/A+A/636/A74/rvbank','-out':'Name,BJD,DRVmlcnzp,e_DRVmlcnzp,Flag','-out.max':'unlimited'},timeout=80)
print(r.status_code,flush=True)
(p/'harps.tsv').write_bytes(r.content)
