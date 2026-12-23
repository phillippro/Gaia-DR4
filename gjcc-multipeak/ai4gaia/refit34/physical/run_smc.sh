#!/bin/bash
set -eu
mkdir -p runs
execute_run() {
  read -r s k l seed n steps mode <<< "$1"
  python -u smc.py "$s" "$k" "$l" "$seed" "$n" "$steps" "$mode" > "runs/smc_${s}_${k}_${l}_${seed}_${mode}.log" 2>&1
}
export -f execute_run
for seed in 412 523 634; do
for row in '12 H dark' '12 L dark' '12 H ms' '12 L ms' '17 L dark' '17 L ms';do
 echo "$row $seed 4096 16 direct"
done
for row in '12 H dark' '12 L dark';do echo "$row $seed 4096 16 directfree";done
done | xargs -P "${JOBS:-5}" -I% bash -c 'execute_run "$1"' _ %
