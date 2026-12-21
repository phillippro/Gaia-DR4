fetchdata(){ curl -sSL --max-time 85 "$2" -o "$1" & }
for k in harps03 harps15 espsbart; do fetchdata $k.tsv "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/693/A297/$k&-out.max=unlimited";done
fetchdata hip.tsv 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/311/hip2&HIP=15510&-out.all'
wait
