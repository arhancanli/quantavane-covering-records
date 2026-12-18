#!/bin/zsh
# K-35 PS1 kit, p = 16,231 (c_0, c_1, c_2 of L_p(389a1,T) mod p^2 by one-step overconvergent symbols on Gamma0(389*16231)).
#   zsh $BSD/k35/kit_16231.zsh start 8   -> 8 detached parts (each ~2 MB RAM,
#        ~3.0 CPU-hours in total: ~25 min per part on a free core); logs runs/ps1_16231/part_k.log with START / RESULT lines
#   zsh $BSD/k35/kit_16231.zsh final 8   -> after 8 RESULT lines (~7 min, ~30 MB)
# Disk: 25 MB of part files. Never touches runs/b214_20261216/certR16231.
H=$BSD/k35
T=$BSD/full/runs/sha389_20261125/sha389_A_table.txt
O=$H/runs/ps1_16231; K=${2:-8}; mkdir -p $O
if [[ $1 == start ]]; then
  cc -O2 -o $H/bin/k35_ps1 $H/k35_ps1.c || exit 1
  for k in {0..$((K-1))}; do nohup $H/bin/k35_ps1 $T part 16231 $K $k $O > $O/part_$k.log 2>&1 &! ; done
  echo "launched $K parts; expect $K RESULT lines in $O/part_*.log"
elif [[ $1 == final ]]; then
  n=$(grep -l RESULT $O/part_*.log | wc -l | tr -d ' '); [[ $n == $K ]] || { echo "only $n/$K parts done"; exit 2; }
  $H/bin/k35_ps1 $T final 16231 $K $O | tee $O/final.log
  awk '{p=$2; q=p*p; ok=($4==0 && $5==0 && $8==0); if(!ok) print "FAIL: c0/c1 != 0 mod p^2 or m0mismatch > 0 (method or run error)";
        else if($6 % q != 0) print "DECIDES: c2 mod p^2 =", $6, "!= 0  =>  Sha(389a1)[16231^oo] = 0 by Thm K35-A(iii); c2 mod p =", $6 % p, "(expected 0)";
        else print "c2 == 0 mod p^2: run the two-moment (mod p^3) version, Thm K35-A(iv)"}' $O/final.log | tee -a $O/final.log
fi
