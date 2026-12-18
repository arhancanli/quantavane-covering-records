# FACTORY D4-C2 grammar G_y (y = 1 control, y = 3 main, y = 5 optional): lossless "multiply by y" BS(m+1,m) -> BS(M+1,M), M = y m + (y-1)/2.
# Output pair P1 = (X,Y) of length M+1 = slots {(y+1)/2 U, (y-1)/2 V}; pair P2 = (Z,W) of length M = slots {(y-1)/2 U, (y+1)/2 V}
# (U = length m+1, V = length m).  BS(M+1,M) := (X+Y, X-Y, Z+W, Z-W); this is BS iff N_X+N_Y+N_Z+N_W = 0 (shifts >= 1) and X,Y (Z,W)
# have complementary supports, guaranteed by the slot contents below.  Slot content (32 options): (sp*H1, sq*H2) halves
# A=(E+F)/2,B=(E-F)/2 (or C,D for V) in either order, or a full sequence (E/F or G/H) to X with 0 to Y or vice versa; each optionally reversed.
# Exhaustive over all layouts and contents by meet in the middle on the concatenated ACF key over a set of generic instances.
import itertools, sys, numpy as np
from collections import defaultdict
def val(s): return np.array([1 if c=='+' else -1 for c in s],dtype=np.int64)
def load(m,k):
    out=[]
    for line in open(f'bank/bs_{m}.txt'):
        p=line.split(); out.append([val(x) for x in p[1:5]])
    step=max(1,len(out)//k); return out[::step][:k]
OPTS=[]
for rev in (0,1):
    for (p,q) in ((0,1),(1,0)):
        for sp in (1,-1):
            for sq in (1,-1): OPTS.append(('h',rev,p,q,sp,sq))
    for full in (0,1):
        for who in (0,1):
            for sg in (1,-1): OPTS.append(('f',rev,full,who,sg,0))
assert len(OPTS)==32
def content(inst,typ,o):
    E,F,G,H=inst
    if typ=='U': f1,f2=E,F
    else: f1,f2=G,H
    h=[(f1+f2)//2,(f1-f2)//2]; fu=[f1,f2]
    kind,rev,a,b,s1,s2=o
    if kind=='h': x,y=s1*h[a],s2*h[b]
    else:
        z=np.zeros_like(f1); x,y=(s1*fu[a],z) if b==0 else (z,s1*fu[a])
    if rev: x,y=x[::-1],y[::-1]
    return x,y
def keys(insts,layout,Ltot):
    # returns array (32^k, keylen) of N_X+N_Y over shifts 1..Ltot-1 (padded to Kmax), concatenated over instances
    k=len(layout); combos=list(itertools.product(range(32),repeat=k)); blocks=[]
    for inst in insts:
        m=len(inst[2]); Lout=sum(m+1 if t=='U' else m for t in layout)
        # per slot per option precompute
        pre=[[content(inst,t,OPTS[o]) for o in range(32)] for t in layout]
        X=np.zeros((len(combos),Lout),dtype=np.int64); Y=np.zeros_like(X)
        idx=np.array(combos)
        pos=0
        for si,t in enumerate(layout):
            ln=m+1 if t=='U' else m
            px=np.stack([pre[si][o][0] for o in range(32)]); py=np.stack([pre[si][o][1] for o in range(32)])
            X[:,pos:pos+ln]=px[idx[:,si]]; Y[:,pos:pos+ln]=py[idx[:,si]]; pos+=ln
        K=np.zeros((len(combos),Ltot[inst_id(inst,insts)]),dtype=np.int64)
        for s in range(1,Lout):
            K[:,s-1]=(X[:,:-s]*X[:,s:]).sum(1)+(Y[:,:-s]*Y[:,s:]).sum(1)
        blocks.append(K)
    return combos,np.concatenate(blocks,axis=1)
def inst_id(inst,insts):
    for i,x in enumerate(insts):
        if x is inst: return i
def run(y,insts):
    u1,v1=(y+1)//2,(y-1)//2
    L1=sorted(set(itertools.permutations('U'*u1+'V'*v1))); L2=sorted(set(itertools.permutations('U'*v1+'V'*u1)))
    Ltot=[y*len(i[2])+(y-1)//2 for i in insts]   # = M: shifts 1..M
    gen=0; surv=[]
    k2={}
    for l2 in L2:
        c2,K2=keys(insts,l2,Ltot); d=defaultdict(list)
        for i in range(len(c2)): d[K2[i].tobytes()].append(i)
        k2[l2]=(c2,d)
    for l1 in L1:
        c1,K1=keys(insts,l1,Ltot); neg=(-K1)
        for l2 in L2:
            c2,d=k2[l2]; gen+=len(c1)*len(c2)
            for i in range(len(c1)):
                hit=d.get(neg[i].tobytes())
                if hit:
                    for j in hit: surv.append((''.join(l1),c1[i],''.join(l2),c2[j]))
    return gen,surv
if __name__=='__main__':
    y=int(sys.argv[1]); ms=[int(x) for x in sys.argv[2].split(',')]; per=int(sys.argv[3])
    insts=[i for m in ms for i in load(m,per)]
    gen,surv=run(y,insts)
    with open(f'out/factory_y{y}_survivors.txt','w') as f:
        for s in surv: f.write(f"{s[0]} {list(s[1])} {s[2]} {list(s[3])}\n")
    print(f"RESULT factory D4-C2 y={y} instances={len(insts)} ms={ms} generated={gen} survivors={len(surv)}")
