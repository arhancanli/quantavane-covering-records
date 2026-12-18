# Claim A: profiles on the 8-point core; every (cL,kR) rule fails; also other types on this core.
from itertools import combinations, product
P=[tuple(map(int,l.split())) for l in open("core.txt")]
N=len(P)
def o(a,b,c): 
    A,B,C=P[a],P[b],P[c]; return (B[0]-A[0])*(C[1]-A[1])-(B[1]-A[1])*(C[0]-A[0])
assert all(P[i][0]<P[i+1][0] for i in range(N-1)) and all(o(*t)!=0 for t in combinations(range(N),3))
def inside(p,x,y,z):
    s=o(x,y,z)>0; return (o(x,y,p)>0)==s and (o(y,z,p)>0)==s and (o(z,x,p)>0)==s
def convex(S):
    return all(not any(inside(q[i],*[q[j] for j in range(4) if j!=i]) for i in range(4)) for q in combinations(S,4))
quads=[q for q in combinations(range(N),4) if convex(q)]
pent=[q for q in combinations(range(N),5) if convex(q)]
# chain lengths: cL(p) longest cup ending at p, etc. (cup = consecutive triples ccw)
def longest(sign, ending):
    # best[(i,j)] longest chain ending with i<j
    best={}
    for j in range(N):
        for i in range(j):
            best[(i,j)]=max([2]+[best[(h,i)]+1 for h in range(i) if (o(h,i,j)>0)==(sign>0)])
    if ending: return [max([1]+[best[(i,p)] for i in range(p)]) for p in range(N)]
    # starting at p: run on reversed order equivalently -> recompute with start tracking
    st={}
    for i in range(N-1,-1,-1):
        for j in range(i+1,N):
            st[(i,j)]=max([2]+[st[(j,k)]+1 for k in range(j+1,N) if (o(i,j,k)>0)==(sign>0)])
    return [max([1]+[st[(p,j)] for j in range(p+1,N)]) for p in range(N)]
cL=longest(1,True); kL=longest(-1,True); cR=longest(1,False); kR=longest(-1,False)
prof=list(zip(cL,kL,cR,kR))
print("pentagons:",len(pent),"convex quads:",len(quads))
print("profiles (cL,kL,cR,kR):",prof)
types={'cL_kR':lambda p:(p[0],p[3]),'cL_kL':lambda p:(p[0],p[1]),'cR_kR':lambda p:(p[2],p[3]),'cL_cR':lambda p:(p[0],p[2]),'full':lambda p:p}
for name,f in types.items():
    vals=sorted(set(f(p) for p in prof)); good=0
    for bits in product([0,1],repeat=len(vals)):
        col={v:b for v,b in zip(vals,bits)}
        c=[col[f(prof[i])] for i in range(N)]
        if not any(len(set(c[i] for i in q))==1 for q in quads): good+=1
    mono=[q for q in quads if len(set(f(prof[i]) for i in q))==1]
    print(f"type {name}: values={len(vals)} rules={2**len(vals)} good_rules={good} single-class convex quads={mono}")
# brief premise cL+kR<=n-1
print("points with cL+kR>4:",[i for i in range(N) if cL[i]+kR[i]>4])
