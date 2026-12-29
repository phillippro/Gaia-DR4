import numpy as np,json
np.savez('data.npz',**{k:np.array(v) for k,v in json.load(open('inputs.json')).items()})
for k,v in json.load(open('initial.json')).items():np.save(k,v)
