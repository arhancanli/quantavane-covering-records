# Referee 19 Dec: Yang x3 on Turyn T-sequences of known base sequences (own brute force), plus Y3 on random quadruples.
import itertools, random
def npaf(x,s): return sum(x[i]*x[i+s] for i in range(len(x)-s))
def bs(n):  # first BS(n+1,n) found by brute force
    L1=list(itertools.product((1,-1),repeat=n+1)); L2=list(itertools.product((1,-1),repeat=n))
    cd={}
    for C in L2:
        for D in L2: cd.setdefault(tuple(npaf(C,s)+npaf(D,s) for s in range(1,n+1)),(C,D))
    for A in L1:
        for B in L1:
            k=tuple(-(npaf(A,s)+npaf(B,s)) for s in range(1,n+1))
            if k in cd: return A,B,*cd[k]
def poly_add(*terms):
    # terms: (shift, seq, sign); returns dict pos->value
    out={}
    for sh,seq,sg in terms:
        for i,v in seq.items(): out[i+sh]=out.get(i+sh,0)+sg*v
    return {k:v for k,v in out.items() if v!=0}
def refl(seq): return {-i:v for i,v in seq.items()}
def tot_npaf(seqs,lo,hi):
    tot=[]
    for s in range(1,hi-lo):
        tot.append(sum(sq.get(i,0)*sq.get(i+s,0) for sq in seqs for i in range(lo,hi)))
    return tot
for n in (2,3,4,5):
    E,F,G,H=bs(n); u=n+1; t=2*n+1
    assert all(npaf(E,s)+npaf(F,s)+npaf(G,s)+npaf(H,s)==0 for s in range(1,n+1))
    P={i:(E[i]+F[i])//2 for i in range(u)}; Q={i:(E[i]-F[i])//2 for i in range(u)}
    R={u+i:(G[i]+H[i])//2 for i in range(n)}; S={u+i:(G[i]-H[i])//2 for i in range(n)}
    P,Q,R,S=[{k:v for k,v in d.items() if v} for d in (P,Q,R,S)]
    assert all(v==0 for v in tot_npaf([P,Q,R,S],0,t)), "Turyn T-seq"
    b=t; c=2*t+u-1
    X=poly_add((0,P,1),(0,R,1),(c,refl(Q),1)); Y=poly_add((0,Q,1),(0,S,1),(c,refl(P),-1))
    Z=poly_add((b,P,1),(b,R,-1),(c+b,refl(S),1)); W=poly_add((b,Q,1),(b,S,-1),(c+b,refl(R),-1))
    cover=[0]*(3*t); bad=0
    for sq in (X,Y,Z,W):
        for i,v in sq.items():
            if not(0<=i<3*t) or abs(v)!=1: bad+=1
            else: cover[i]+=1
    tsok = bad==0 and all(x==1 for x in cover) and all(v==0 for v in tot_npaf([X,Y,Z,W],0,3*t))
    print(f"BS({n+1},{n}) E={E} F={F} G={G} H={H}: Yang x3 output TS({3*t}) ok={tsok}")
# Y3 on random integer quadruples, random c, b: sum of aperiodic autocorrelations (all shifts incl. 0) scales by 3
random.seed(5); fails=0
for trial in range(300):
    tl=random.randint(1,7); P,Q,R,S=[{i:random.randint(-3,3) for i in range(tl)} for _ in range(4)]
    c=random.randint(-20,20); b=random.randint(-20,20)
    X=poly_add((0,P,1),(0,R,1),(c,refl(Q),1)); Y=poly_add((0,Q,1),(0,S,1),(c,refl(P),-1))
    Z=poly_add((b,P,1),(b,R,-1),(c+b,refl(S),1)); W=poly_add((b,Q,1),(b,S,-1),(c+b,refl(R),-1))
    def acf(seqs,s): return sum(sq[i]*sq.get(i+s,0) for sq in seqs for i in sq)
    for s in range(0,60):
        if acf([X,Y,Z,W],s)!=3*acf([P,Q,R,S],s): fails+=1; break
print("RESULT ref_yang Y3_random_fails=%d" % fails)
