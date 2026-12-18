import sys; sys.path.insert(0,'.')
from atpA import cstar
import math
which=sys.argv[1]
if which=='good':   # det Good family, alpha
    alpha=float(sys.argv[2])
    for k in [1,2,3,4,6]:
        for t in [0,1,2,4,6]:
            an='1'*k+'0'+('10'*t+'0')*k
            cs=cstar(an,'det',hi=6.0,alpha=alpha); print('GOOD alpha=%.4f k=%d t=%d len=%d cstar=%.8f'%(alpha,k,t,len(an),cs or 0),flush=True)
elif which=='mw':
    model=sys.argv[2]
    for k in [1,2,3,4,6,8,12,16,24,32]:
        an='1'*k+'0'*(k+(2 if model=='bpts' else 1))
        cs=cstar(an,model); print('TEMPLATE %s k=%d cstar=%.10f'%(model,k,cs or 0),flush=True)
