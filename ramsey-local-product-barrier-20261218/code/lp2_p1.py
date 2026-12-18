# A-18 program 1 (symbolic): every 2-ary local product rule F over 2-colour seeds is killed by a
# multiplicative template K0/K1/K2x/K2y (Theorem LP2). Inputs: relation types per coordinate in {E,R,B}.
import itertools, json, sys
S=['E','R','B']; C=['R','B']
INP=[(x,y) for x in S for y in S if (x,y)!=('E','E')]
def witnesses(F):
    w=[]
    if F[('E','R')]==F[('E','B')]: w.append(('K0x',F[('E','R')]))          # {x}x[n2] mono, size n2
    if F[('R','E')]==F[('B','E')]: w.append(('K0y',F[('R','E')]))          # [n1]x{y} mono, size n1
    for a in C:
        for b in C:
            if F[('E',b)]==F[(a,'E')]==F[(a,b)]: w.append(('K1',a,b,F[(a,b)]))   # a-clique x b-clique
    for a in C:
        if F[(a,'R')]==F[(a,'B')]:
            for b in C:
                if F[('E',b)]==F[(a,'R')]: w.append(('K2x',a,b,F[(a,'R')]))   # a-clique X, disjoint b-cliques fibres
    for b in C:
        if F[('R',b)]==F[('B',b)]:
            for a in C:
                if F[(a,'E')]==F[('R',b)]: w.append(('K2y',a,b,F[('R',b)]))
    return w
dead=0; cnt={}; out={}
for bits in itertools.product(C,repeat=8):
    F=dict(zip(INP,bits)); w=witnesses(F)
    if w: dead+=1
    for t in {x[0] for x in w}: cnt[t]=cnt.get(t,0)+1
    out[''.join(b[0] for b in bits)]=[list(x) for x in w]
# red: drop K1 -> survivors must appear (template K1 is load-bearing)
def surv(drop):
    s=0
    for bits in itertools.product(C,repeat=8):
        F=dict(zip(INP,bits)); w=[x for x in witnesses(F) if x[0] not in drop]
        s+= (not w)
    return s
red1=surv({'K1'}); red2=surv({'K2x','K2y'})
json.dump(out,open('lp2_p1_witness.json','w'))
print('RESULT lp2_p1 rules=256 killed=%d by_template=%s red_noK1_survivors=%d red_noK2_survivors=%d'%(dead,cnt,red1,red2))
