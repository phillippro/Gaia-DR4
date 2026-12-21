export OPENBLAS_NUM_THREADS=1
while [ ! -s testfit.py ];do sleep 2;done
python - <<'PY'
import pandas as pd,numpy as np
d=pd.read_csv('calibration.csv');a=np.loadtxt('al.txt');a[:,7]-=d.estimate.values;np.savetxt('full.txt',a)
PY
sed "s/'cal.txt'/'full.txt'/;s/'test'+mode/'full'+mode/" testfit.py > fullfit.py
python fullfit.py corr 31 >full.out
