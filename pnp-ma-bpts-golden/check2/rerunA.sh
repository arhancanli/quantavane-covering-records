#!/bin/zsh
# Second check (18 Dec): re-run program A (atpA.py) on the 13 comparison annotations and on the multi-round family.
P=${PYTHON:-python3}   # any Python 3 with numpy and scipy
cd ${0:A:h}/../code
echo "START rerunA $(date)"
while read model an; do
  $P -I atpA.py one $model $an
done < ../logs/cmp_list.txt
famF(){ $P -I -c "import sys; a,b,m=map(int,sys.argv[1:]); print('1'+'1'*a+'0'*(a+2)+('1'+'1'*b+'0'*(b+2))*m+'0')" $1 $2 $3; }
for abm in "0 0 1" "0 3 3" "0 6 6" "0 9 10" "0 13 20"; do
  an=$(famF ${=abm}); echo "FAM a,b,m=$abm len=${#an}"; $P -I atpA.py one bpts $an
done
echo "RESULT rerunA done $(date)"
