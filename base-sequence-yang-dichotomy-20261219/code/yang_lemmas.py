# Checks for the Yang-reflection family Y(c,beta): X = P+R + z^c Q~, Y = Q+S - z^c P~, Z = z^b (P-R) + z^(c+b) S~,
# W = z^b (Q-S) - z^(c+b) R~, with T~(z) = T(1/z) (index i -> c - i).  (1) Lemma Y3 identity on random integer sequences:
# sum of aperiodic ACFs of X,Y,Z,W at shifts != 0 equals 3 * (sum for P,Q,R,S) -- tested for arbitrary P,Q,R,S, every shift.
# (2) Lemma YS / YB by brute force over all t <= 9, all U (= supp P u supp Q) with U, V nonempty, all c, beta in [-4t, 6t].
import itertools, random
def acf_all(seqd):   # seqd: dict pos->val ; returns dict shift->sum
    out={}; items=list(seqd.items())
    for i,a in items:
        for j,b in items:
            if j>i: out[j-i]=out.get(j-i,0)+a*b
    return out
def build(P,Q,R,S,c,b):
    X={};Y={};Z={};W={}
    def add(D,pos,v):
        if v: D[pos]=D.get(pos,0)+v
    t=len(P)
    for i in range(t):
        add(X,i,P[i]+R[i]); add(Y,i,Q[i]+S[i]); add(Z,b+i,P[i]-R[i]); add(W,b+i,Q[i]-S[i])
        add(X,c-i,Q[i]); add(Y,c-i,-P[i]); add(Z,c+b-i,S[i]); add(W,c+b-i,-R[i])
    return X,Y,Z,W
rnd=random.Random(5); bad=0; trials=0
for _ in range(3000):
    t=rnd.randint(1,9); P,Q,R,S=[[rnd.randint(-3,3) for _ in range(t)] for _ in range(4)]
    c=rnd.randint(-3*t,6*t); b=rnd.randint(-3*t,6*t)
    tot={}
    for D in build(P,Q,R,S,c,b):
        for s,v in acf_all(D).items(): tot[s]=tot.get(s,0)+v
    base={}
    for T in (P,Q,R,S):
        for s,v in acf_all(dict(enumerate(T))).items(): base[s]=base.get(s,0)+v
    trials+=1
    if any(tot.get(s,0)!=3*base.get(s,0) for s in set(tot)|set(base)): bad+=1
print(f"LEMMA Y3 random arbitrary sequences: trials={trials} failures={bad}")
ts_ok=[];bs_ok=0;cases=0
for t in range(2,10):
    for k in range(1,t):
        for U in itertools.combinations(range(t),k):
            U=set(U); V=set(range(t))-U
            for c in range(-4*t,6*t):
                for b in range(-4*t,6*t):
                    cases+=1
                    F1=set(range(t)); F3={c-x for x in U}; G2={b+x for x in range(t)}; G3={b+c-x for x in V}
                    parts=[F1,F3,G2,G3]
                    disj=sum(len(p) for p in parts)==len(set().union(*parts))
                    if disj:
                        allp=set().union(*parts)
                        if max(allp)-min(allp)+1==3*t: ts_ok.append((t,tuple(sorted(U)),c,b))
                    F=F1|F3; G=G2|G3
                    if not (F1&F3) and not (G2&G3) and max(F)-min(F)+1==len(F) and max(G)-min(G)+1==len(G): bs_ok+=1
shapes=set((t,U==tuple(range(len(U))) or U==tuple(range(t-len(U),t)), b==t or b==-t) for t,U,c,b in ts_ok)
print(f"LEMMA YS brute: cases={cases} TS-outputs={len(ts_ok)} all_BS_shaped_input_and_|beta|=t={all(s[1] and s[2] for s in shapes)}")
print(f"LEMMA YB brute: BS-outputs={bs_ok}")
