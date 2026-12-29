from fetch import *
import json
with cf.ThreadPoolExecutor(4) as p:list(p.map(get,[('lc'+str(r['sequence_number'])+'.fits','https://mast.stsci.edu/api/v0.1/Download/file?uri='+r['dataURL']) for r in json.load(open('obs'))['data']]))
