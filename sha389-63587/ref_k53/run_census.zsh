# REFEREE K-53: own D(p) census on [1.5e6, 1.0262e8] in 6 detached shards (nice 15); RESULT lines in census_*.log
cd ${0:A:h}
P=~/quantavane-engine/.venv/bin/python
b=(1500000 18000000 35000000 52000000 69000000 86000000 102620000)
for i in {1..6}; do
  ( print "START shard $i $(date '+%T')"; nice -n 15 $P -I refD.py scan $b[$i] $b[$((i+1))]; print "END $(date '+%T')" ) > census_$i.log 2>&1 &
done
wait
print "RESULT census-all $(grep -h RESULT census_*.log | tr '\n' ' ')"
