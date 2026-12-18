# Independent ES construction E_n: blocks T_i = X(i+2, n-i) (cups-caps extremal), exact integers.
import sys
from fractions import Fraction as F
from itertools import combinations
def orient(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def maxslope(P):
    s=None
    for p,q in combinations(P,2):
        v=F(q[1]-p[1],q[0]-p[0]); s=v if s is None or v>s else s
    return s
def genpos(P):
    return all(orient(*t)!=0 for t in combinations(P,3))
def place(L,R):
    # R to the right of L, every L-R slope > every intra slope of L and R
    dx=max(p[0] for p in L)+1-min(p[0] for p in R)
    sm=[s for s in (maxslope(L),maxslope(R)) if s is not None]; sm=max(sm) if sm else F(0)
    dy=max(sm*(r[0]+dx-p[0])+p[1]-r[1] for p in L for r in R); dy=int(dy)+1
    while True:
        R2=[(r[0]+dx,r[1]+dy) for r in R]
        if genpos(L+R2): return L+R2
        dy+=1
memo={}
def Xkl(k,l):
    if k==2 or l==2: return [(0,0)]
    if (k,l) not in memo: memo[(k,l)]=place(Xkl(k-1,l),Xkl(k,l-1))
    return memo[(k,l)]
def En(n):
    blocks=[Xkl(i+2,n-i) for i in range(n-1)]
    W=max(max(p[0] for p in B) for B in blocks)+1
    H=max(max(abs(p[1]) for p in B) for B in blocks)+1
    sm=max([maxslope(B) for B in blocks if len(B)>1])
    D=10*W; E=max(1,int(sm))*10*W+10*H   # block i at (iD, i^2 E)
    while True:
        pts=[]; 
        for i,B in enumerate(blocks):
            pts+=[(p[0]+i*D,p[1]+i*i*E,i) for p in B]
        P=[(x,y) for x,y,_ in pts]
        intra=max(maxslope(B) for B in blocks if len(B)>1)
        inter=min(F(q[1]-p[1],q[0]-p[0]) for p,q in combinations(pts,2) if p[2]!=q[2])
        if inter>intra and genpos(P): return pts, intra, inter
        E=E*2+1
n=int(sys.argv[1]); pts,a,b=En(n)
assert all(pts[i][0]<pts[i+1][0] for i in range(len(pts)-1))
with open(f"myE{n}.txt","w") as f:
    for x,y,l in pts: f.write(f"{x} {y} {l}\n")
print(f"myE{n}: N={len(pts)} sizes={[sum(1 for p in pts if p[2]==i) for i in range(n-1)]} P1 intra_max<inter_min={a<b} maxcoord={max(max(abs(x),abs(y)) for x,y,_ in pts):.3e}")
