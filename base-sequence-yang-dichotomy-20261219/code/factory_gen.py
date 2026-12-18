# FACTORY D4-C2 grammar G3* (program 2, independent of factory3.py: hashed sort-matching, int16, general splits).
# Lossless "multiply by 3" BS(m+1,m) -> BS(u',v') with u'+v' = 3(2m+1), ANY split: output pair P1 = (X,Y) = concatenation of k1 slots,
# P2 = (Z,W) = the other 6-k1 slots, slots = 3 U (len m+1) + 3 V (len m); 32 contents per slot as in factory3.py.  Output quadruple
# (X+Y, X-Y, Z+W, Z-W) is a BS(u',v') iff N_X+N_Y+N_Z+N_W = 0 at all shifts >= 1.  Plus control: Yang's x3 (Seberry-Yamada Restatement 5.24).
import itertools, sys, numpy as np
def val(s): return np.array([1 if c=='+' else -1 for c in s],dtype=np.int16)
def load(m,k,off=0):
    out=[[val(x) for x in l.split()[1:5]] for l in open(f'bank/bs_{m}.txt')]
    return out[off::max(1,len(out)//k)][:k]
OPTS=[('h',r,p,1-p,s1,s2) for r in (0,1) for p in (0,1) for s1 in (1,-1) for s2 in (1,-1)]+\
     [('f',r,a,w,s,0) for r in (0,1) for a in (0,1) for w in (0,1) for s in (1,-1)]
def content(inst,t,o):
    E,F,G,H=inst; f1,f2=(E,F) if t=='U' else (G,H)
    h=[(f1+f2)//2,(f1-f2)//2]; fu=[f1,f2]; kind,r,a,b,s1,s2=o
    if kind=='h': x,y=s1*h[a],s2*h[b]
    else:
        z=np.zeros_like(f1); x,y=(s1*fu[a],z) if b==0 else (z,s1*fu[a])
    return (x[::-1],y[::-1]) if r else (x,y)
RNG=np.random.default_rng(12345)
def hashes(insts,layout,R):
    k=len(layout); idx=np.array(list(itertools.product(range(32),repeat=k)),dtype=np.int64); h=np.zeros(len(idx),dtype=np.int64)
    for ii,inst in enumerate(insts):
        m=len(inst[2]); Lo=sum(m+1 if t=='U' else m for t in layout)
        X=np.zeros((len(idx),Lo),dtype=np.int16); Y=np.zeros_like(X); pos=0
        for si,t in enumerate(layout):
            ln=m+1 if t=='U' else m; pre=[content(inst,t,o) for o in OPTS]
            X[:,pos:pos+ln]=np.stack([p[0] for p in pre])[idx[:,si]]; Y[:,pos:pos+ln]=np.stack([p[1] for p in pre])[idx[:,si]]; pos+=ln
        for s in range(1,Lo):
            col=(X[:,:-s]*X[:,s:]).sum(1,dtype=np.int64)+(Y[:,:-s]*Y[:,s:]).sum(1,dtype=np.int64)
            h+=col*R[ii][s]
    return idx,h
def yang3(inst):   # control: Seberry-Yamada 5.24, T-sequences of length 3t
    E,F,G,H=inst; A=(E+F)//2;B=(E-F)//2;C=(G+H)//2;D=(G-H)//2; z=np.zeros(len(E),dtype=np.int16); zp=np.zeros(len(G),dtype=np.int16)
    X=np.concatenate([A,C,z,zp,B[::-1],zp]); Y=np.concatenate([B,D,z,zp,-A[::-1],zp])
    Z=np.concatenate([z,zp,A,-C,z,D[::-1]]); W=np.concatenate([z,zp,B,-D,z,-C[::-1]])
    acf=lambda x:[int((x[:-s]*x[s:]).sum()) for s in range(1,len(x))]
    tot=[a+b+c+d for a,b,c,d in zip(acf(X),acf(Y),acf(Z),acf(W))]
    cover=(np.abs(X)+np.abs(Y)+np.abs(Z)+np.abs(W))
    S=np.nonzero(np.abs(X)+np.abs(Y))[0]; runs=1+int((np.diff(S)>1).sum())
    return all(v==0 for v in tot) and bool((cover==1).all()), runs
if __name__=='__main__':
    ms=[int(x) for x in sys.argv[1].split(',')]; per=int(sys.argv[2]); off=int(sys.argv[3])
    insts=[i for m in ms for i in load(m,per,off)]
    allb=[[val(x) for x in l.split()[1:5]] for m in range(1,8) for l in open(f'bank/bs_{m}.txt')]
    yc=[yang3(i) for i in allb]
    print(f"CONTROL yang3 TS ok {sum(a for a,_ in yc)}/{len(yc)}; X/Y support runs: {sorted(set(r for _,r in yc))}",flush=True)
    R=[RNG.integers(1,2**62,size=64)|1 for _ in insts]
    slots='UUUVVV'; gen=0; surv=[]; splits=[]
    for k1 in (2,3):
        for c1 in sorted(set(itertools.combinations(slots,k1))):
            rest=list(slots)
            for ch in c1: rest.remove(ch)
            splits.append((''.join(c1),''.join(rest)))
    for c1,c2 in splits:
        L1=sorted(set(itertools.permutations(c1))); L2=sorted(set(itertools.permutations(c2)))
        H2=[]
        for l2 in L2:
            i2,h2=hashes(insts,l2,R); o=np.argsort(h2); H2.append((l2,i2[o],h2[o]))
        ns=0
        for l1 in L1:
            i1,h1=hashes(insts,l1,R); t=-h1
            for l2,i2,h2 in H2:
                gen+=len(i1)*len(i2)
                lo=np.searchsorted(h2,t,'left'); hi=np.searchsorted(h2,t,'right')
                for a in np.nonzero(hi>lo)[0]:
                    for b in range(lo[a],hi[a]): surv.append((''.join(l1),list(i1[a]),''.join(l2),list(i2[b]))); ns+=1
        print(f"SPLIT {c1}|{c2} survivors={ns}",flush=True)
    with open('out/factory_gen_survivors.txt','w') as f:
        for s in surv: f.write(f"{s}\n")
    print(f"RESULT factory D4-C2 G3* instances={len(insts)} ms={ms} generated={gen} survivors={len(surv)} (hash-matched; exact re-check below)")
