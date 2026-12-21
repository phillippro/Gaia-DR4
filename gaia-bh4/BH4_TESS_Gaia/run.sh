set -e
export OPENBLAS_NUM_THREADS=1
g++ -shared -fPIC -O3 orb.cpp -o orb.so
python lc.py
python compress.py
python rotate.py >rotation.txt
python position.py >position.txt
python period.py >period.txt
bash batch.sh
bash second.sh
for m in shared sharedcirc spot spotcirc;do python joint.py $m 41 >${m}41.log;done
for m in base off;do python joint.py $m 122 >${m}122.log;done
python stats.py base 71 >stats.txt
python prior.py
python diag.py base 71
