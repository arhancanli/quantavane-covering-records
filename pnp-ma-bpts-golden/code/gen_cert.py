#!/usr/bin/env python3
"""Analytic certificate family for E.BPTIME[n] not in BPTS[n^c], c < phi (route26 Thm 26.1).
Proof: S(eps,y,d-y) with y=d/2; 0 0 -> (E)BPTS[c^2 d/2]; m inner rounds R_j: rand speedup x1, det speedups x_i=x1 c^{1-i}
(i=2..j), j+1 slowdowns: T -> c^2 x1, x1 = T/S_j, S_j = sum_{i<=j} c^{1-i} + c^{1-j}; final 0 -> c T_m."""
import sys, json
from fractions import Fraction as F
def build(c, j, m, d):
    an='1'+'00'; xs=[d/2]; T=c*c*(d/2)
    Sj=sum(c**(1-i) for i in range(1,j+1))+c**(1-j)
    for _ in range(m):
        x1=T/Sj; xr=[x1*c**(1-i) for i in range(1,j+1)]
        an+='1'*j+'0'*(j+1); xs+=xr; T=c*c*x1
    an+='0'
    return an,xs,T
if __name__=='__main__':
    c=F(sys.argv[1]); j=int(sys.argv[2]); m=int(sys.argv[3]); d=F(sys.argv[4]); out=sys.argv[5]
    an,xs,T=build(c,j,m,d)
    json.dump({'model':'bpts','c':str(c),'d':str(d),'eps':'1/1000','annotation':an,'x':[str(v) for v in xs],
               'predicted_final':str(c*T)},open(out,'w'))
    print('GEN',out,'len',len(an),'predicted final/d=%.6f'%float(c*T/d))
