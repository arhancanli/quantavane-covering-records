# Exhaustive enumeration of BS(m+1,m) (E,F len m+1; G,H len m; sum of aperiodic ACFs = 0), meet in the middle.
import itertools, random, sys, json
def acf(x):
    n=len(x); return [sum(x[i]*x[i+s] for i in range(n-s)) for s in range(1,n)]
def bank(m, keep=60, seed=1):
    rnd=random.Random(seed)
    seqs1=list(itertools.product((1,-1),repeat=m+1)); a1=[acf(x) for x in seqs1]   # shifts 1..m
    seqs0=list(itertools.product((1,-1),repeat=m)); a0=[acf(x)+[0] for x in seqs0]  # shifts 1..m-1, pad shift m
    gh={}
    for i in range(len(seqs0)):
        for j in range(len(seqs0)):
            k=tuple(-(a0[i][s]+a0[j][s]) for s in range(m)); gh.setdefault(k,[]).append((i,j))
    total=0; res=[]
    for i in range(len(seqs1)):
        for j in range(len(seqs1)):
            k=tuple(a1[i][s]+a1[j][s] for s in range(m))
            L=gh.get(k)
            if L:
                for (p,q) in L:
                    total+=1
                    if len(res)<keep: res.append((seqs1[i],seqs1[j],seqs0[p],seqs0[q]))
                    elif rnd.random()<0.02: res[rnd.randrange(keep)]=(seqs1[i],seqs1[j],seqs0[p],seqs0[q])
    return total,res
if __name__=='__main__':
    for m in range(1,int(sys.argv[1])+1):
        t,res=bank(m)
        s=lambda x:''.join('+' if v>0 else '-' for v in x)
        with open(f'bank/bs_{m}.txt','w') as f:
            for r in res: f.write(f"{m} {s(r[0])} {s(r[1])} {s(r[2])} {s(r[3])}\n")
        print(f"BANK m={m} raw_count={t} kept={len(res)}",flush=True)
