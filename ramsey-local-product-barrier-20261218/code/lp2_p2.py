# A-18 program 2 (independent, constructive): random 2-colour seeds; for every rule (own bit order) build the
# explicit witness set in the product, check it is monochromatic, and compare with the exact product clique number.
import random, itertools, sys
def maxclique(n, A):           # A[i] = set of neighbours; plain recursive search with size bound
    best=0
    def rec(R, P):
        nonlocal best
        if R+len(P)<=best: return
        if not P:
            best=max(best,R); return
        P=sorted(P, key=lambda v:-len(A[v]&P))
        while P:
            if R+len(P)<=best: return
            v=P.pop(0); rec(R+1, [u for u in P if u in A[v]])
    rec(0, list(range(n)))
    return best
def maxclique_set(V, A):
    best=[]
    def rec(R,P):
        nonlocal best
        if len(R)+len(P)<=len(best): return
        if not P:
            if len(R)>len(best): best=R[:]
            return
        while P:
            if len(R)+len(P)<=len(best): return
            v=P.pop(0); rec(R+[v],[u for u in P if u in A[v]])
    rec([], list(V)); return best
def seed(n, rng):
    col={}
    for i in range(n):
        for j in range(i+1,n): col[(i,j)]=col[(j,i)]=rng.choice('RB')
    return col
def cliq(n,col,c,V=None):
    V=list(range(n)) if V is None else V
    A={i:{j for j in V if j!=i and col[(i,j)]==c} for i in V}
    return maxclique_set(V,A)
def packing(n,col,b,s):
    # greedy: s disjoint b-cliques, common size t = min size
    rem=list(range(n)); fam=[]
    for _ in range(s):
        if not rem: return 0,[]
        K=cliq(n,col,b,rem); fam.append(K); rem=[v for v in rem if v not in K]
    t=min(len(K) for K in fam); return t,[K[:t] for K in fam]
ORDER=[(y,x) for y in 'ERB' for x in 'ERB' if (x,y)!=('E','E')]   # different bit order from program 1
def run(trial,n1,n2):
    rng=random.Random(1000+trial); c1=seed(n1,rng); c2=seed(n2,rng)
    om1={c:cliq(n1,c1,c) for c in 'RB'}; om2={c:cliq(n2,c2,c) for c in 'RB'}
    V=[(x,y) for x in range(n1) for y in range(n2)]
    def rel(col,u,v): return 'E' if u==v else col[(u,v)]
    viol=0; minratio=9e9; reds=0
    for r in range(256):
        F={ORDER[i]:('R' if (r>>i)&1 else 'B') for i in range(8)}
        def colour(p,q): return F[(rel(c1,p[0],q[0]), rel(c2,p[1],q[1]))]
        def mono(Sset):
            cs={colour(p,q) for p,q in itertools.combinations(Sset,2)}; return len(cs)<=1
        cands=[]
        if F[('E','R')]==F[('E','B')]: cands.append([(0,y) for y in range(n2)])
        if F[('R','E')]==F[('B','E')]: cands.append([(x,0) for x in range(n1)])
        for a in 'RB':
            for b in 'RB':
                if F[('E',b)]==F[(a,'E')]==F[(a,b)]: cands.append([(x,y) for x in om1[a] for y in om2[b]])
                if F[(a,'R')]==F[(a,'B')]==F[('E',b)]:
                    t,fam=packing(n2,c2,b,len(om1[a])); cands.append([(x,y) for x,K in zip(om1[a],fam) for y in K])
                if F[('R',b)]==F[('B',b)]==F[(a,'E')]:
                    t,fam=packing(n1,c1,a,len(om2[b])); cands.append([(x,y) for y,K in zip(om2[b],fam) for x in K])
        good=[S for S in cands if mono(S)]
        if not good: viol+=1; continue
        w=max(len(S) for S in good)
        # theorem lower bound (rule independent)
        lb=min(n1,n2,min(len(om1[a])*len(om2[b]) for a in 'RB' for b in 'RB'))
        tb=min(min(len(om1[a])*packing(n2,c2,b,len(om1[a]))[0], len(om2[b])*packing(n1,c1,a,len(om2[b]))[0]) for a in 'RB' for b in 'RB')
        lb=min(lb,tb)
        if w<lb: viol+=1
        # RED: K2 without disjointness (reuse one b-clique as every fibre) must fail mono for some rule
        for a in 'RB':
            for b in 'RB':
                if F[(a,'R')]==F[(a,'B')]==F[('E',b)] and F[(a,'E')]!=F[('E',b)]:
                    Sbad=[(x,y) for x in om1[a] for y in om2[b]]
                    if len(om1[a])>1 and not mono(Sbad): reds+=1
    # exact product clique number on a few rules as a consistency check
    ex=0
    for r in (rng.sample(range(256),6) if n1*n2<=42 else []):
        F={ORDER[i]:('R' if (r>>i)&1 else 'B') for i in range(8)}
        for c in 'RB':
            A={p:set() for p in V}
            for p,q in itertools.combinations(V,2):
                if F[(rel(c1,p[0],q[0]),rel(c2,p[1],q[1]))]==c: A[p].add(q); A[q].add(p)
            ex=max(ex,len(maxclique_set(V,A)))
    return viol,reds,ex
tv=0; tr=0
for trial,(n1,n2) in enumerate([(6,7),(9,10),(10,11),(11,12),(12,13)]):
    v,rd,ex=run(trial,n1,n2); tv+=v; tr+=rd
    print('trial',trial,n1,n2,'violations',v,'red_fired',rd,'sample_exact_omega',ex,flush=True)
print('RESULT lp2_p2 trials=5 rules=256 violations=%d red_fired=%d'%(tv,tr))
