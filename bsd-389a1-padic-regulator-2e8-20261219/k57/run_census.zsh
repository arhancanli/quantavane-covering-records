#!/bin/zsh
# K-57 Program 2 census of D(p) = 0 for 389a1 on (102,600,000, 200,000,000], 8 single-threaded chunks, nice 15, ~2 MB each.
cd ${0:A:h}
B=./bin/k57_jac; LO=102600000; HI=200000000; n=8; w=$(( (HI-LO)/n ))
print "START k57 census $(date '+%F %T %z')" > out/census.log
for i in {0..7}; do a=$(( LO + i*w )); b=$(( i==7 ? HI : LO + (i+1)*w )); nice -n 15 $B census $a $b 2000 > out/census_$i.txt & done
nice -n 15 $B census 16000 16500 0 > out/ctrl_16231.txt &
nice -n 15 $B census 32667000 32668000 0 > out/ctrl_32667367.txt &
K57_RED=1 nice -n 15 $B census 150000000 150200000 0 > out/red_census.txt &
wait
for f in out/census_*.txt out/ctrl_*.txt out/red_census.txt; do grep -h -E '^(RESULT|DZERO|FLAG)' $f | sed "s|^|$f: |" >> out/census.log; done
print "RESULT k57 census done $(date '+%F %T %z')" >> out/census.log
