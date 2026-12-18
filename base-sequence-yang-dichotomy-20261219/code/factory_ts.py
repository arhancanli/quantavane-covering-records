# FACTORY D4-C2 grammar TSY3: does a Yang-type x3 rule multiply T-SEQUENCES (not only base sequences)?  Input: TS (P,Q,R,S) of
# length t (disjoint supports covering [0,t), sum of ACFs 0).  Output: X,Y,Z,W of length 3t, three blocks of length t:
#   block1: X = a1 P + a2 R, Y = a3 Q + a4 S, Z = W = 0          (orientation o1 in {id, rho})
#   block2: Z = a5 P + a6 R, W = a7 Q + a8 S, X = Y = 0          (orientation o2)
#   block3: each input sent to one output (4^4 maps) with sign, orientation o3 in {id, rho, split}; split = Yang's own placement
#           (reverse [0,u) and [u,t) separately, u = first-part length; defined only for Turyn inputs).  Coverage is automatic.
# Yang's x3 (Seberry-Yamada 5.24) is the template o1=o2=id, o3=split, block3 X<-Q, Y<- -P, Z<-S, W<- -R (positive control).
import itertools, sys, numpy as np
def val(s): return np.array([1 if c=='+' else -1 for c in s],dtype=np.int32)
def turyn(E,F,G,H):
    A=(E+F)//2;B=(E-F)//2;C=(G+H)//2;D=(G-H)//2; z=np.zeros(len(G),dtype=np.int32); zu=np.zeros(len(E),dtype=np.int32)
    return [np.concatenate([A,z]),np.concatenate([B,z]),np.concatenate([zu,C]),np.concatenate([zu,D])],len(E)
def yang3(T,u):
    P,Q,R,S=T; t=len(P); z=np.zeros(t,dtype=np.int32)
    sp=lambda v:np.concatenate([v[:u][::-1],v[u:][::-1]])
    return [np.concatenate([P+R,z,sp(Q)]),np.concatenate([Q+S,z,-sp(P)]),np.concatenate([z,P-R,sp(S)]),np.concatenate([z,Q-S,-sp(R)])]
def sumacf(Ms):
    L=Ms[0].shape[-1]; return np.stack([sum((M[...,:-s]*M[...,s:]).sum(-1) for M in Ms) for s in range(1,L)],-1)
def orient(v,o,u):
    if o==0: return v
    if o==1: return v[::-1]
    return np.concatenate([v[:u][::-1],v[u:][::-1]])
B3=[(mp,sg,o3) for mp in itertools.product(range(4),repeat=4) for sg in itertools.product((1,-1),repeat=4) for o3 in (0,1,2)]
def survivors(T,u,allow_split,cand=None):
    t=len(T[0]); out=[]
    for a in itertools.product((1,-1),repeat=8):
        for o1 in (0,1):
            for o2 in (0,1):
                if cand is not None and (a,o1,o2) not in cand: continue
                P,Q,R,S=[orient(v,o1,u) for v in T]; b1=[a[0]*P+a[1]*R,a[2]*Q+a[3]*S]
                P2,Q2,R2,S2=[orient(v,o2,u) for v in T]; b2=[a[4]*P2+a[5]*R2,a[6]*Q2+a[7]*S2]
                rows=[i for i,(mp,sg,o3) in enumerate(B3) if (allow_split or o3<2) and (cand is None or i in cand[(a,o1,o2)])]
                blk3=np.zeros((len(rows),4,t),dtype=np.int32)
                for r,i in enumerate(rows):
                    mp,sg,o3=B3[i]
                    for inp in range(4): blk3[r,mp[inp]]+=sg[inp]*orient(T[inp],o3,u)
                z=np.zeros((len(rows),t),dtype=np.int32); one=lambda v:np.broadcast_to(v,(len(rows),t))
                X=np.concatenate([one(b1[0]),z,blk3[:,0]],1); Y=np.concatenate([one(b1[1]),z,blk3[:,1]],1)
                Z=np.concatenate([z,one(b2[0]),blk3[:,2]],1); W=np.concatenate([z,one(b2[1]),blk3[:,3]],1)
                ok=~(sumacf([X,Y,Z,W])!=0).any(-1)
                for r in np.nonzero(ok)[0]: out.append(((a,o1,o2),rows[r]))
    return out
if __name__=='__main__':
    bank=lambda m:[[val(x) for x in l.split()[1:5]] for l in open(f'bank/bs_{m}.txt')]
    # positive control + main run on Turyn inputs (BS-shaped TS)
    T0,u0=turyn(*bank(3)[5]); s=survivors(T0,u0,True)
    gen=len(B3)*1024
    def refine(s,T,u,split):
        cand={}
        for k,i in s: cand.setdefault(k,set()).add(i)
        return survivors(T,u,split,cand) if cand else []
    for m in (4,5,6):
        for inst in bank(m)[:2]: T,u=turyn(*inst); s=refine(s,T,u,True)
    yangctl=[x for x in s if x[0]==((1,1,1,1,1,-1,1,-1),0,0) and B3[x[1]]==((1,0,3,2),(-1,1,-1,1),2)]
    nsplit=sum(1 for x in s if B3[x[1]][2]==2); nrho=len(s)-nsplit
    print(f"TURYN-INPUT survivors={len(s)} (o3=split {nsplit}, o3 in id/rho {nrho}); Yang control found={len(yangctl)}",flush=True)
    # main question: inputs = generic (non-interval) TS = Yang x3 outputs; split placement undefined -> id/rho only
    s2=[x for x in s if B3[x[1]][2]<2]; s3=None
    gen2=len([b for b in B3 if b[2]<2])*1024
    first=True
    for m in (1,2,3):
        for inst in bank(m)[:2]:
            T,u=turyn(*inst); TY=yang3(T,u); assert not sumacf(TY).any()
            s3=survivors(TY,0,False) if first else refine(s3,TY,0,False); first=False
    print(f"GENERIC-TS (Yang-output inputs) survivors={len(s3)} of {gen2} templates; BS-input id/rho survivors={nrho}")
    with open('out/factory_ts_survivors.txt','w') as f:
        for x in s: f.write(f"turyn {x[0]} {B3[x[1]]}\n")
        for x in s3: f.write(f"generic {x[0]} {B3[x[1]]}\n")
    print(f"RESULT factory D4-C2 TSY3 generated={gen+gen2} survivors_turyn={len(s)} survivors_generic={len(s3)}")
