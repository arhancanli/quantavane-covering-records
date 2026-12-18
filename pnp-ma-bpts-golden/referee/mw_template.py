# Green test: MW Thm 5.3 template 1^k 0^{k+2} in the referee's rules, x_i = x1 c^{1-i}, x1 = d/S_k (tight, valid).
# Expected: final/d = c^3/S_k -> c^2(c-1); contradiction iff c < r1 = 1.46557 (as k grows).
import sys; sys.path.insert(0,sys.argv[1])
from fractions import Fraction as F
import ref_check as R
def run(c,k,d=F(10**14)):
    S=sum(c**(1-i) for i in range(1,k+1))+c**(1-k); x=[d/S*c**(1-i) for i in range(1,k+1)]
    s=R.start(d,x[0],F(1,1000))
    for xi in x[1:]: R.R2(s,xi)
    for _ in range(k+2): R.SLOW(s,c)
    assert not s.pre
    return float(s.t/d)
for c in (F(1465,1000),F(1466,1000)):
    print('RESULT MWtemplate c=%s k=40 ratio=%.6f'%(float(c),run(c,40)))
