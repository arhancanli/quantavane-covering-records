#!/bin/zsh
# k53_red.zsh: red control for program A (planted wrong a_p => psi_m != 0 mod p must be flagged at every prime)
cd ${0:A:h}
~/quantavane-engine/.venv/bin/python -I -c "
import cypari2; pari=cypari2.Pari(); E=pari('ellinit([0,1,1,-2,0])')
ps=[int(x) for x in pari('primes([100000,100600])')]
print(''.join(f'{p} {int(pari.ellap(E,p))+2}\n' for p in ps),end='')" > out/red_in.txt
./bin/k53_eds < out/red_in.txt | awk '$4=="ERR"{print $1}' | sort -u | wc -l | read nerr
print "RED-A1 planted a_p+2 primes=$(wc -l < out/red_in.txt | tr -d ' ') flagged=$nerr"
rm -f out/red_in.txt
