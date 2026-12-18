# Claim C checks: exact t* via LP (float HiGHS + exact rational primal/dual certificates); S16 certificate; PART* on S16;
# plus ES-16 signotope cores for the other profile types.
import sys, json
from fractions import Fraction as Fr
from itertools import combinations, product
import numpy as np
from scipy.optimize import linprog
RUNS="../../runs/"
def sig_orient(N,s):
    T={t:(1 if c=='+' else -1) for t,c in zip(combinations(range(N),3),s)}
    return lambda a,b,c: T[(a,b,c)]
def pts_orient(P):
    def o(a,b,c):
        A,B,C=P[a],P[b],P[c]; d=(B[0]-A[0])*(C[1]-A[1])-(B[1]-A[1])*(C[0]-A[0]); assert d!=0; return 1 if d>0 else -1
    return o
def type_sets(N,o,a,b):
    """all subsets (as frozensets) with no a-cup and no b-cap, by DFS in x-order"""
    out=[]
    def dfs(chosen,cu,ca,start):
        out.append(frozenset(chosen))
        for k in range(start,N):
            ncu={};nca={};ok=True
            for i in chosen:
                c=max([2]+[cu[(h,i)]+1 for h in chosen if h<i and o(h,i,k)>0]); d=max([2]+[ca[(h,i)]+1 for h in chosen if h<i and o(h,i,k)<0])
                if c>=a or d>=b: ok=False;break
                ncu[(i,k)]=c;nca[(i,k)]=d
            if not ok: continue
            if a<=1 or b<=1: continue
            if a==2 and chosen: continue   # a 2-cup = any 2 points
            if b==2 and chosen: continue
            cu2=dict(cu);cu2.update(ncu);ca2=dict(ca);ca2.update(nca)
            dfs(chosen+[k],cu2,ca2,k+1)
    dfs([],{},{},0)
    return out
def maximal(sets):
    sets=sorted(set(sets),key=len,reverse=True); keep=[]
    for s in sets:
        if not any(s<=t for t in keep): keep.append(s)
    return keep
def tstar(N,o,n,exact=False):
    cols=[]; allT={}
    for a in range(2,n+1):
        T=type_sets(N,o,a,n+2-a); allT[a]=T
        cols+=[(a,s) for s in maximal(T) if s]
    m=len(cols); nt=n-1
    c=np.zeros(m+1); c[-1]=1
    A=np.zeros((N+nt,m+1)); bu=np.zeros(N+nt)
    for j,(a,s) in enumerate(cols):
        for p in s: A[p,j]=-1
        A[N+a-2,j]=1
    A[N:, -1]=-1; bu[:N]=-1
    r=linprog(c,A_ub=A,b_ub=bu,bounds=[(0,None)]*(m+1),method='highs')
    if not exact: return r.fun, None
    z=[max(Fr(0),Fr(-r.ineqlin.marginals[p]).limit_denominator(2000)) for p in range(N)]
    M=sum(max(sum((z[p] for p in s),Fr(0)) for s in allT[a]) for a in allT)
    lo=sum(z)/M
    y=[max(Fr(0),Fr(v).limit_denominator(2000)) for v in r.x[:m]]
    cov=min(sum(y[j] for j,(a,s) in enumerate(cols) if p in s) for p in range(N))
    hi=max(sum(y[j] for j,(a2,s) in enumerate(cols) if a2==a) for a in range(2,n+1))/cov
    return r.fun,(lo,hi,[max(len(s) for s in allT[a]) for a in allT])
def table(n,N):
    rows=[l.strip() for l in open(f"s{n}_N{N}.txt")]
    best=-1;arg=None;vals=[]
    for s in rows:
        v,_=tstar(N,sig_orient(N,s),n); vals.append(v)
        if v>best: best,arg=v,s
    _,(lo,hi,ms)=tstar(N,sig_orient(N,arg),n,exact=True)
    near=sum(1 for v in vals if v>best-1e-7)
    print(f"LP n={n} N={N}: sets={len(rows)} max_t*(float)={best:.9f} argmax exact lo={lo} hi={hi} exact={lo==hi} slack={1-hi} sets_at_max={near}")
    return rows,vals
table(5,6); table(5,7); r6,v6=table(6,6)
# Prop F: n=6, N=5 set with t*=12/31 > N/sum m_a
rows=[l.strip() for l in open("s6_N5.txt")]; found=[]
for s in rows:
    v,(lo,hi,ms)=tstar(5,sig_orient(5,s),6,exact=True)
    if lo==hi and hi>Fr(5,sum(ms)): found.append((hi,Fr(5,sum(ms))))
print("Prop F n=6 N=5: sets with t*>N/sum(m_a):",len(found),"max",max(found) if found else None)
# S16 certificate
d=json.load(open(RUNS+"es18_20261218/cert_S16.json")); P=[tuple(p) for p in d["points"]]
Pf=[tuple(map(int,l.split())) for l in open(RUNS+"es17_20261218/S16_xy.txt")]
assert P==Pf
o=pts_orient(P); n=6; N=16
TS={a:set(type_sets(N,o,a,n+2-a)) for a in range(2,n+1)}
ma={a:max(len(s) for s in TS[a]) for a in TS}
ok_type=all(frozenset(s) in TS[a] for a,s,w in d["cert"])
cov=[sum(Fr(w) for a,s,w in d["cert"] if p in s) for p in range(N)]
tsum={a:sum((Fr(w) for a2,s,w in d["cert"] if a2==a),Fr(0)) for a in range(2,n+1)}
print(f"S16 cert: cols={len(d['cert'])} all_cols_typed={ok_type} min_cover={min(cov)} max_cover={max(cov)} type_sums={ {a:str(v) for a,v in tsum.items()} } m_a={ma} sum={sum(ma.values())} => t*=1 exactly: {min(cov)>=1 and max(tsum.values())<=1 and sum(ma.values())==N}")
# PART*: partition into one type set per a in x-order
L={a:[s for s in TS[a] if len(s)==ma[a]] for a in TS}
part=0
for A4 in L[4]:
    for A3 in L[3]:
        if A3&A4: continue
        for A5 in L[5]:
            if A5&(A3|A4): continue
            part+=1
print("S16 PART* (x-order) partitions found:",part, "(max-size type sets:",{a:len(L[a]) for a in L},")")
# ES-16 other cores
def cvx_quads(N,o):
    def ins(p,x,y,z):
        s=o2(x,y,z); return o2(x,y,p)==s and o2(y,z,p)==s and o2(z,x,p)==s
    def o2(a,b,c):
        t=sorted([a,b,c]); sgn=1
        perm=[a,b,c]; inv=sum(1 for i in range(3) for j in range(i+1,3) if perm[i]>perm[j])
        return o(*t)*(-1)**inv
    return [q for q in combinations(range(N),4) if not any(ins(q[i],*[q[j] for j in range(4) if j!=i]) for i in range(4))]
for t in ["cL_kL","cR_kR","cL_cR","cL_kR"]:
    cores=json.load(open(RUNS+f"es16_20261218/es16_core_{t}_n5.json")); data=[]; vals=set()
    for c in cores:
        N=c["N"]; o=sig_orient(N,c["sig"])
        ok_sig=all(sum(1 for x,y in zip(v,v[1:]) if x!=y)<=1 for q in combinations(range(N),4) for v in [[o(*tr) for tr in combinations(q,3)]])
        quads=cvx_quads(N,o); pent=[f for f in combinations(range(N),5) if all(q in set(quads) for q in combinations(f,4))]
        def chain(sign,end):
            best={}
            for j in range(N):
                for i in range(j): best[(i,j)]=max([2]+[best[(h,i)]+1 for h in range(i) if o(h,i,j)==sign])
            if end: return [max([1]+[best[(i,p)] for i in range(p)]) for p in range(N)]
            st={}
            for i in range(N-1,-1,-1):
                for j in range(i+1,N): st[(i,j)]=max([2]+[st[(j,k)]+1 for k in range(j+1,N) if o(i,j,k)==sign])
            return [max([1]+[st[(p,j)] for j in range(p+1,N)]) for p in range(N)]
        cL,kL,cR,kR=chain(1,True),chain(-1,True),chain(1,False),chain(-1,False)
        f={'cL_kL':lambda i:(cL[i],kL[i]),'cR_kR':lambda i:(cR[i],kR[i]),'cL_cR':lambda i:(cL[i],cR[i]),'cL_kR':lambda i:(cL[i],kR[i])}[t]
        data.append((ok_sig,len(pent),quads,[f(i) for i in range(N)])); vals|={f(i) for i in range(N)}
    vals=sorted(vals); good=0
    for bits in product([0,1],repeat=len(vals)):
        col=dict(zip(vals,bits))
        if all(not any(len({col[pr[i]] for i in q})==1 for q in quads) for _,_,quads,pr in data): good+=1
    print(f"ES-16 core {t}: sets={len(cores)} valid_signotopes={all(x[0] for x in data)} pentagons={sum(x[1] for x in data)} values={len(vals)} good_rules={good}")
