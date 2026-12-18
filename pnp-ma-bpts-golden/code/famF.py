import sys; sys.path.insert(0,'.')
from atpA import cstar, opt
def F(a,b,m): return '1'+'1'*a+'0'*(a+2)+('1'+'1'*b+'0'*(b+2))*m+'0'
for a in [2,4,8]:
  for b in [2,4,8,16]:
    for m in [1,2,4,8]:
      an=F(a,b,m); print('FAM a=%d b=%d m=%d len=%d cstar=%.8f'%(a,b,m,len(an),cstar(an,'bpts') or 0),flush=True)
