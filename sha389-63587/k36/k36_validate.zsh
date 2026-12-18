#!/bin/zsh
# K-36 validation of the HC program (k36_hc.c). Writes out/k36_validate.log; last line RESULT PASS/FAIL.
#   zsh $BSD/k36/k36_validate.zsh      (~2 min, < 50 MB)
H=$BSD
B=$H/k36/bin/k36_hc; T=$H/full/runs/sha389_20261125/sha389_A_table.txt; L=$H/k36/out/k36_validate.log
cc -O3 -Wall -o $B $H/k36/k36_hc.c || exit 1
: > $L; fail=0; n=0
echo "START k36 validate $(date)" >> $L
# (1) every prime of K-35's table (k35/out/k35_cmp.tsv: p, a_p, c0, c1, c2): HC must equal it exactly (same table, same sign)
for row in ${(f)"$(tail -n +2 $H/k35/out/k35_cmp.tsv)"}; do
  p=${${(s:	:)row}[1]}; c2=${${(s:	:)row}[5]}
  out=$($B $T all $p); echo "$out" >> $L; n=$((n+1))
  set -A f ${=out}
  if [[ ${f[4]} != 0 || ${f[5]} != 0 || ${f[6]} != $c2 || ${f[8]} != 0 ]]; then echo "MISMATCH vs K-35 at p=$p: $out (K-35 c2 $c2)" >> $L; fail=1; fi
done
echo "HC vs K-35 table: $n primes compared" >> $L
# (2) third and fourth algorithms inside the same file at p <= 47: brute level-p^3 first moments, plain level-p^3 Riemann sums
for p in 5 7 11 13 17 19 23 29 31 37 41 43 47; do
  a=$($B $T all $p); b=$($B $T brute $p); r=$($B $T riem $p); echo "$b" >> $L; echo "$r" >> $L
  set -A fa ${=a}; set -A fb ${=b}; set -A fr ${=r}
  [[ ${fb[-1]} == 0 && ${fa[4]} == ${fr[4]} && ${fa[5]} == ${fr[5]} && ${fa[6]} == ${fr[6]} && ${fa[6]} == ${fb[6]} ]] || { echo "MISMATCH brute/riem p=$p" >> $L; fail=1; }
done
# (3) the referee's independent program (checks/chk_k35_ms.log, own symbols, level-p^4 sums): c2(HC) == -c2(referee) mod p^2
for line in ${(f)"$(grep '^p .* c2 mod p^2 = ' $H/checks/chk_k35_ms.log)"}; do
  set -A f ${=line}; p=$f[2]; rc=$f[16]
  out=$($B $T all $p); set -A g ${=out}
  s=$(( (g[6] + rc) % (p*p) ))
  echo "referee p $p c2_ref $rc c2_HC ${g[6]} sum_mod_p2 $s" >> $L
  [[ $s == 0 ]] || { echo "MISMATCH vs referee p=$p" >> $L; fail=1; }
done
# (4) reds: one table value +1 must break the run (c0 or c1 != 0 or T_p mismatches) at every prime 5..23
for p in 5 7 11 13 17 19 23; do
  out=$($B $T all $p red | tail -1); echo "red $out" >> $L; set -A f ${=out}
  [[ ${f[4]} != 0 || ${f[5]} != 0 || ${f[8]} != 0 ]] || { echo "RED DID NOT FIRE p=$p" >> $L; fail=1; }
done
[[ $fail == 0 ]] && echo "RESULT PASS k36 validate $(date)" >> $L || echo "RESULT FAIL k36 validate $(date)" >> $L
tail -1 $L
