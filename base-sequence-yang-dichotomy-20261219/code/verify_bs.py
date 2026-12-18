# Independent checker: lines "n A B C D" (+/- strings); BS(n+1,n) iff lens n+1,n+1,n,n and sum of aperiodic ACFs is 0 at every shift >= 1
# (equivalently: sum over all shifts incl. 0 of the four ACFs == 4n+2).  Reds: one flipped entry must FAIL.
import sys, random
def val(s): return [1 if c=='+' else -1 for c in s]
def nacf(x,s): return sum(x[i]*x[i+s] for i in range(len(x)-s))
def is_bs(n,seqs):
    if [len(x) for x in seqs]!=[n+1,n+1,n,n]: return False
    if any(sum(nacf(x,s) for x in seqs)!=0 for s in range(1,n+1)): return False
    tot=sum(nacf(x,0) for x in seqs)+2*sum(sum(nacf(x,s) for x in seqs) for s in range(1,n+1))
    return tot==4*n+2
ok=bad=redfail=0
for line in open(sys.argv[1]):
    p=line.split()
    if len(p)<5: continue
    n=int(p[0]); seqs=[val(x) for x in p[1:5]]
    if is_bs(n,seqs):
        ok+=1
        r=random.Random(n*7+ok); k=r.randrange(4); i=r.randrange(len(seqs[k])); seqs[k][i]*=-1
        if is_bs(n,seqs): redfail+=1
    else: bad+=1
print(f"VERIFY {sys.argv[1]} ok={ok} bad={bad} reds_not_failing={redfail}")
