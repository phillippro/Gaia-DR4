#!/bin/bash
#SBATCH --job-name=bd_expand
#SBATCH --partition=cpu
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more GJ_PHASES="$1" GJ_CLOCK=bary
i=$SLURM_ARRAY_TASK_ID
case "$2" in
 test) python -u gl229/expanded.py test ;;
 orbit) python -u gl229/expanded.py "$i" "$3" ;;
 joint)
   a=(base shared night night_shared vary vary_shared omit omit_shared scale scale_shared)
   n=${6:-8}
   k=${a[i/n]}
   m=$((1-i/4%2)); r=$((i/2%2));s=$((i%2))
   python -u gl229/bridge_pair.py "$k" "$m" "$r" "$s" "$3" "$4" "$5"
   python -u gl229/history.py "$k" "$m" "$r" "$s" "$3" ;;
 calib)
   a=(base night vary omit scale)
   k=${a[i/8]}
   python -u gl229/common_error.py "$k" $((1-i/4%2)) $((i/2%2)) $((i%2)) "$3" ;;
 dynamics)
   a=(base shared night night_shared)
   k=${a[i/8]}
   python -u gl229/coherent.py "$k" $((1-i/4%2)) $((i/2%2)) $((i%2)) "$3" "$4" "$5" "$6" ;;
 *) exit 2 ;;
esac
date -u
