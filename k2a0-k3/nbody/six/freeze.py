import numpy as np,json
from pathlib import Path
def freeze():
 d={k:v.tolist() for k,v in np.load('data.npz').items()}
 json.dump(d,open('inputs.json','w'),separators=(',',':'))
 json.dump({str(f):np.load(f).tolist() for f in [Path('opt%d.npy'%i) for i in [3,22,31,32,23,33]]+[Path('trial31.npy')]},open('initial.json','w'))
if __name__=='__main__':freeze()
