# Referee 19 Dec: all BS(n+1,n) for n = 3..8 by meet in the middle (own code); Thm 2.2 products; Lemma P (a), (b), (c).
import itertools, numpy as np, sys
def seqs(L): return np.array(list(itertools.product((1,-1),repeat=L)),dtype=np.int8)
def npafs(X,n):  # rows: sequences; returns shifts 1..n
    L=X.shape[1]; return np.stack([ (X[:,:L-s].astype(np.int32)*X[:,s:]).sum(1) if s<L else np.zeros(len(X),np.int32) for s in range(1,n+1)],1)
def G(x,n_last):  # the 8 maps on a sequence x (tuple), indices 0..len-1
    L=len(x); alt=tuple(x[i]*(-1)**i for i in range(L)); R=lambda y: tuple(reversed(y)); neg=lambda y: tuple(-v for v in y)
    base={'id':x,'R':R(x),'Alt':alt,'RAlt':R(alt)}
    out={}
    for k,v in base.items(): out['+'+k]=v; out['-'+k]=neg(v)
    return out
bank={}
for n in range(3,9):
    L1=seqs(n+1); L2=seqs(n); N1=npafs(L1,n); N2=npafs(L2,n)
    cd={}
    for i in range(len(L2)):
        s=N2[i]+N2
        for j in range(len(L2)): cd.setdefault(s[j].tobytes(),[]).append((i,j))
    sols=[]
    for i in range(len(L1)):
        s=-(N1[i]+N1)
        for j in range(len(L1)):
            for (k,l) in cd.get(s[j].tobytes(),()): sols.append((tuple(L1[i]),tuple(L1[j]),tuple(L2[k]),tuple(L2[l])))
    # Thm 2.2 products
    t0=set(); ti=set(); tc=set(); viol_a=0; viol_b=0; c_cases=0; c_bad=0; c_types=set(); bD=set()
    for A,B,C,D in sols:
        t0.add(A[0]*B[0]*A[n]*B[n])
        for i in range(1,(n+1)//2 if n%2 else n//2): ti.add(A[i]*B[i]*A[n-i]*B[n-i])
        for i in range(0,n//2): tc.add(C[i]*D[i]*C[n-1-i]*D[n-1-i])
        gA=G(A,n)
        if any(B==v for v in gA.values()): viol_a+=1
        gC=G(C,n)
        for k,v in gC.items():
            if D==v: bD.add(k[1:])
        for k,v in gA.items():
            if all(B[p]==v[p] for p in range(1,n)):
                c_cases+=1; c_types.add(k[1:])
                ends=(B[0]!=v[0])+(B[n]!=v[n])
                if ends!=1: c_bad+=1
    print(f"n={n} sols={len(sols)} a0b0anbn={sorted(t0)} interior_AB={sorted(ti)} CD_all_i={sorted(tc)} | P(a)viol={viol_a} P(b) D=phi(C) types={sorted(bD)} | P(c) cases={c_cases} not_one_end={c_bad} types={sorted(c_types)}")
print("RESULT ref_lemmaP done")
