#!/bin/zsh
# K-36 fixed final step for the K-35 PS1 kit at p = 16,231 (replaces the awk of k35/kit_16231.zsh final; referee fixes F1, F2, F3).
# Reads k35/runs/ps1_16231/part_*.log and part_*.bin READ-ONLY; writes only into k36/runs/.
#   zsh $BSD/k36/final_16231.zsh            (~7 min, ~30 MB; after 4 RESULT lines)
#   zsh $BSD/k36/final_16231.zsh selftest   (verdict logic on synthetic lines)
# Verdict (exit 0 only on ACCEPT):
#   ACCEPT     c0 = c1 = 0 mod p^2, m0mismatch = 0, c2 = 0 mod p, c2 != 0 mod p^2 (v_p(c2) = 1), AND the second program (HC, k36)
#              gives the same c0, c1, c2 mod p^2. Then prints the acceptance line  PS1 16231 128 0 0 <c2> m0mismatch 0.
#   FAIL       c0 or c1 != 0, m0mismatch > 0, wrong p or a_p, c2 != 0 mod p (contradicts Thm K35-A(v) since D(16231) = 0),
#              or the two programs disagree.                                                                   (exit 1)
#   UNDECIDED  c2 = 0 mod p^2 (v_p(c2) >= 2): the mod-p^3 two-moment run (Thm K35-A(iv)) is needed.            (exit 2)
#   PENDING    PS1 parts not finished, or the HC result missing.                                              (exit 3)
H=$BSD
O=$H/k35/runs/ps1_16231; R=$H/k36/runs; T=$H/full/runs/sha389_20261125/sha389_A_table.txt
mkdir -p $R
verdict(){  # $1 = PS1 line, $2 = HC line (may be empty)
  awk -v ps="$1" -v hc="$2" 'BEGIN{ n = split(ps, a, " "); p = 16231; q = p*p;
    if(n < 8 || a[1] != "PS1" || a[7] != "m0mismatch"){ print "PENDING: no PS1 line"; exit 3 }
    if(a[2] != p || a[3] != 128){ print "FAIL: wrong p or a_p:", ps; exit 1 }
    c0 = a[4]; c1 = a[5]; c2 = a[6]; mis = a[8];
    if(c0 != 0 || c1 != 0 || mis != 0){ print "FAIL: c0 =", c0, "c1 =", c1, "m0mismatch =", mis, "(must be 0, 0, 0): method or run error"; exit 1 }
    if(c2 % p != 0){ print "FAIL: c2 mod p =", c2 % p, "!= 0, contradicting Thm K35-A(v) (D(16231) = 0): method or run error"; exit 1 }
    if(c2 == 0){ print "UNDECIDED: c2 = 0 mod p^2, v_p(c2) >= 2; run the mod-p^3 two-moment version (Thm K35-A(iv))"; exit 2 }
    k = c2 / p; m = split(hc, b, " ");
    if(m < 8 || b[1] != "HC"){ print "PS1 alone: v_p(c2) = 1, c2 =", c2, "= p *", k, "; PENDING the second program (k36 HC kit)"; exit 3 }
    if(b[2] != p || b[4] != c0 || b[5] != c1 || b[6] != c2 || b[8] != 0){ print "FAIL: the two programs disagree: PS1", c0, c1, c2, "HC", b[4], b[5], b[6], "tpmismatch", b[8]; exit 1 }
    print "PS1 16231 128 0 0", c2, "m0mismatch 0";
    print "ACCEPT: v_p(c2) = 1 (c2 = 16231 *", k, "mod p^2), PS1 and HC agree on c0, c1, c2 mod p^2  =>  Sha(389a1)[16231^oo] = 0 by Thm K35-A(iii)";
    exit 0 }'; }
if [[ $1 == selftest ]]; then
  for t in "PS1 16231 128 0 0 81155 m0mismatch 0 nballs 1 secs 1|HC 16231 128 0 0 81155 tpmismatch 0" \
           "PS1 16231 128 0 0 81155 m0mismatch 0 nballs 1 secs 1|HC 16231 128 0 0 97386 tpmismatch 0" \
           "PS1 16231 128 0 0 5 m0mismatch 0 nballs 1 secs 1|HC 16231 128 0 0 5 tpmismatch 0" \
           "PS1 16231 128 0 0 0 m0mismatch 0 nballs 1 secs 1|HC 16231 128 0 0 0 tpmismatch 0" \
           "PS1 16231 128 0 7 81155 m0mismatch 0 nballs 1 secs 1|HC 16231 128 0 7 81155 tpmismatch 0" \
           "PS1 16231 128 0 0 81155 m0mismatch 3 nballs 1 secs 1|" \
           "PS1 16231 128 0 0 81155 m0mismatch 0 nballs 1 secs 1|"; do
    verdict "${t%%|*}" "${t##*|}" | tail -1; echo "  exit $pipestatus[1]"; done; exit 0; fi
n=$(grep -l '^RESULT' $O/part_0.log $O/part_1.log $O/part_2.log $O/part_3.log 2>/dev/null | wc -l | tr -d ' ')
[[ $n == 4 ]] || { echo "PENDING: only $n/4 PS1 parts have a RESULT line ($O/part_*.log)"; exit 3; }
[[ -s $R/ps1_final_16231.log ]] || $H/k35/bin/k35_ps1 $T final 16231 4 $O > $R/ps1_final_16231.log
PS=$(grep '^PS1 ' $R/ps1_final_16231.log | tail -1)
HC=$(grep -h '^HC 16231 ' $R/hc_16231_all.log $R/hc_16231_final.log 2>/dev/null | tail -1)
verdict "$PS" "$HC" | tee $R/verdict_16231.log; exit $pipestatus[1]
