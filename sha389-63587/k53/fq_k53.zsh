#!/bin/zsh
# fast_queue.zsh (BSD lane, full line, step B-II.10, 16 Dec 2026; main queue since B-II.11). Started only by the coordinator.
# Theorem 1 (claims/2026-11-25-sha389-certificate.md; ordinary p only) with the fast pair H (prefix-tree, regular CF)
# and G (generator enumeration, nearest-integer CF), code/b210_fast_{H,G}.c; equivalence: claims/2026-12-16-b2-10-fast-theta.md.
# One process at a time; per-prime timeout TMO s (default 3600); gates: load (LOAD_MAX, default 120), free memory, STOP file.
# Input: a queue file of lines "ord p" (e.g. ../queue_20261215/queue_frontier.txt; "ss" lines are skipped: Theorem 2).
# Output: OUTDIR/fastq.jsonl (one line per prime: H and G outputs), OUTDIR/fastq.log (START / TASK / RESULT lines).
# Checker (independent a_p count, H == G, T_2 != 0): ~/quantavane-engine/.venv/bin/python -I code/b210_fastq_check.py OUTDIR
# Start: see MAIN start below (B-II.11).
# Cost (CPU, this machine, see time.tsv / cost.txt): H + G ~ 2.9e-8 p^2 s per prime at p ~ 1e4..5e4 under load 120.
# ---- B-II.11 (16 Dec 2026): MAIN QUEUE for every uncertified ordinary/anomalous prime 48,859 < p < 100,000 (fastq_queue.txt,
# cheapest first = ascending p). Resumable (done.txt; a prime without a complete H+G pair is re-run, at most MAXATT = 3 attempts),
# ONE child at a time (H, then G), nice 10, memguard MEM_MB (800) on the child's RSS every 1 s, per-program timeout TMO s,
# gates before each prime: load < LOAD_MAX, memory free >= 50%, >= 3 GB free disk; STOP file OUTD/STOP ends between primes.
# Optional SHARD=k/n (k = 0..n-1) runs every n-th prime of the queue (one OUTD per shard; the checker takes several OUTDs).
# Per prime: one jsonl record + one 'RESULT p=...' line (pre-verdict only); at the end the checker writes OUTD/certified_primes.txt.
# A prime COUNTS only by the checker (claims/2026-12-16-b2-11-fast-pipeline.md): pinned sources, H and G records equal on T_0..T_3,
# both exactsum = 0, own a_p != 0 mod p, T_2 != 0 mod p.
# MAIN start (coordinator only):
#   cd $BSD/full/runs/b210_20261216 && nohup zsh fast_queue.zsh fastq_queue.txt fastq_main >/dev/null 2>&1 &!
setopt NO_BG_NICE
zmodload zsh/parameter
FULL=$BSD/full
Q=${1:A}; OUTD=${2:-fastq_out}; [[ $OUTD != /* ]] && OUTD=$PWD/$OUTD; mkdir -p $OUTD/bin $OUTD/tmp
TMO=${TMO:-3600}; LOADMAX=${LOAD_MAX:-120}; MEMKB=$(( ${MEM_MB:-800} * 1024 )); MAXATT=${MAXATT:-3}
LOG=$OUTD/fastq.log; J=$OUTD/fastq.jsonl; DONE=$OUTD/done.txt; touch $J $DONE
CPY=${CPY:-$HOME/quantavane-engine/.venv/bin/python}
TAB=$FULL/runs/sha389_20261125/sha389_A_table.txt
SK=${SHARD%/*}; SN=${SHARD#*/}; [[ -z $SHARD ]] && { SK=0; SN=1; }
export DEVELOPER_DIR=/Library/Developer/CommandLineTools
cc -O3 -mcpu=native -DLANES=4 -o $OUTD/bin/H $FULL/code/b210_fast_H.c || exit 2
cc -O3 -mcpu=native -DLANES=4 -o $OUTD/bin/G $FULL/code/b210_fast_G.c || exit 2
print "START $(date '+%F %T %z') queue=$Q pid=$$ tmo=$TMO mem_mb=${MEM_MB:-800} shard=$SK/$SN sha256=$(shasum -a 256 $FULL/code/b210_fast_H.c $FULL/code/b210_fast_G.c $TAB | awk '{print substr($1,1,16)}' | tr '\n' ' ')" >> $LOG
killkid() { [[ -n $CHILD ]] && kill $CHILD 2>/dev/null; }
trap 'killkid; print "KILLED by signal $(date +%T)" >> $LOG; exit 130' INT TERM
trap 'killkid' EXIT
gate() {
  local l f d
  while true; do
    [[ -e $OUTD/STOP ]] && return 1
    l=$(sysctl -n vm.loadavg | awk '{print int($2)}'); f=$(memory_pressure 2>/dev/null | awk -F': ' '/free percentage/{print int($2)}')
    d=$(df -k $OUTD | awk 'NR==2{print int($4/1024)}')
    (( l < LOADMAX && ${f:-0} >= 50 && d >= 1536 )) && return 0
    print "GATE $(date '+%T') load=$l free=${f}% disk=${d}MB: wait 60 s" >> $LOG; sleep 60
  done
}
run1() {   # run1 PROG p -> OUT (first stdout line, or MEMGUARD/TIMEOUT); PEAK in KB
  local f=$OUTD/tmp/$1.$2 t=0 rss killed=""
  nice -n 10 $OUTD/bin/$1 $TAB theta $2 > $f 2>/dev/null < /dev/null &
  CHILD=$!
  while (( ${#jobstates} > 0 )); do
    rss=$(ps -o rss= -p $CHILD 2>/dev/null | tr -d ' '); (( ${rss:-0} > PEAK )) && PEAK=${rss:-0}
    if (( ${rss:-0} > MEMKB )); then kill $CHILD 2>/dev/null; killed=MEMGUARD; print "MEMGUARD $(date '+%T') $1 p=$2 rss $rss KB" >> $LOG
    elif (( t > TMO )); then kill $CHILD 2>/dev/null; killed=TIMEOUT; print "TIMEOUT $(date '+%T') $1 p=$2 after $t s" >> $LOG; fi
    sleep 1; (( t++ ))
  done
  wait 2>/dev/null; CHILD=""
  OUT=$(head -1 $f 2>/dev/null); [[ -n $killed ]] && OUT=$killed; rm -f $f
}
n=0; i=-1
while read -r kind p <&3; do
  [[ $kind == ord || $kind == anomalous ]] || { [[ -n $p ]] && print "SKIP $kind p=$p (Theorem 2 / not this queue)" >> $LOG; continue; }
  (( i++ )); (( i % SN == SK )) || continue
  grep -qx $p $DONE && continue
  na=$(grep -c "\"p\": $p," $J)
  (( na >= MAXATT )) && { print "FAILED p=$p after $na attempts (skipped)" >> $LOG; continue; }
  gate || { print "STOPPED $(date '+%T') at p=$p" >> $LOG; break; }
  print "TASK $p start $(date '+%T') attempt $(( na + 1 ))" >> $LOG; PEAK=0
  run1 H $p; h=$OUT; run1 G $p; g=$OUT
  print "{\"p\": $p, \"H\": \"$h\", \"G\": \"$g\", \"attempt\": $(( na + 1 )), \"peak_kb\": $PEAK}" >> $J; (( n++ ))
  hs=(${=h}); gs=(${=g})
  if (( ${#hs} == 7 && ${#gs} == 7 )) && [[ $hs[1] == $p && $gs[1] == $p ]]; then
    print $p >> $DONE
    pre=PRE-PASS; [[ "${(j: :)hs[2,5]}" != "${(j: :)gs[2,5]}" ]] && pre="PRE-FAIL(H!=G)"; [[ $hs[6] != 0 || $gs[6] != 0 ]] && pre="PRE-FAIL(exactsum)"
    (( hs[4] % p == 0 )) && pre="PRE-FAIL(T2=0)"
  else pre="INCOMPLETE(resumable)"; fi
  print "RESULT p=$p H=[${hs[2,5]}] G=[${gs[2,5]}] exactsum=${hs[6]:-?}/${gs[6]:-?} secs=${hs[7]:-?}/${gs[7]:-?} peak_kb=$PEAK $pre $(date '+%T')" >> $LOG
done 3< $Q
r=$("$CPY" -I $FULL/code/b210_fastq_check.py $OUTD --write $OUTD/certified_primes.txt 2>&1 < /dev/null | tail -1)
print "CHECK $r" >> $LOG
print "RESULT FASTQ $(date '+%F %T %z') primes_this_run=$n done_total=$(wc -l < $DONE | tr -d ' ') certified_list=$OUTD/certified_primes.txt" >> $LOG
