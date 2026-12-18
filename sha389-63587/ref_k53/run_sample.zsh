# REFEREE K-53 sample run: refT on each sample prime, 6 in parallel, nice 15; plus one full-range (no symmetry) run at 54583.
cd ${0:A:h}
print "START refT sample $(date '+%F %T %z')"
( cat sample.txt | xargs -P 6 -I{} nice -n 15 ./refT ref_table.txt {} ; nice -n 15 ./refT ref_table.txt 54583 1 ) > refT_sample.out 2>&1
print "RESULT refT-sample lines=$(grep -c REFT refT_sample.out) $(date '+%F %T %z')"
