#!/bin/zsh
# K-36 HC kit, p = 16,231: c0, c1, c2 of L_p(389a1, T) mod p^2 by the Hecke-coset convolution program (k36_hc.c).
# Only needed if the one-process run (k36_hc TABLE all 16231 -> runs/hc_16231_all.log) could not finish in a session.
#   zsh $BSD/k36/kit_hc_16231.zsh start 4
#        -> 4 detached parts (rows of the (N+1) x p convolution table); each part ~40 CPU-s (measured scale: 145 CPU-s in all),
#           < 50 MB RAM; resumable: a part whose hc_part_k.bin exists with a RESULT line is skipped. Files: 4 x 3.2 MB.
#   zsh $BSD/k36/kit_hc_16231.zsh final 4
#        -> after 4 RESULT lines: ball assembly (~2 CPU-min, < 80 MB), writes runs/hc_16231_final.log (line "HC 16231 128 c0 c1 c2 ...").
# Then: zsh $BSD/k36/final_16231.zsh  (compares with PS1, prints the verdict).
H=$BSD
B=$H/k36/bin/k36_hc; T=$H/full/runs/sha389_20261125/sha389_A_table.txt; O=$H/k36/runs/hc_16231; K=${2:-4}; mkdir -p $O
if [[ $1 == start ]]; then
  [[ -x $B ]] || cc -O3 -o $B $H/k36/k36_hc.c || exit 1
  for k in {0..$((K-1))}; do
    if [[ -s $O/hc_part_$k.bin ]] && grep -q '^RESULT' $O/part_$k.log 2>/dev/null; then echo "part $k done, skipped"; continue; fi
    nohup $B $T part 16231 $K $k $O > $O/part_$k.log 2>&1 &!
  done; echo "launched; expect $K RESULT lines in $O/part_*.log"
elif [[ $1 == final ]]; then
  n=$(grep -l '^RESULT' $O/part_*.log 2>/dev/null | wc -l | tr -d ' '); [[ $n == $K ]] || { echo "only $n/$K parts done"; exit 2; }
  $B $T final 16231 $K $O | tee $H/k36/runs/hc_16231_final.log
fi
