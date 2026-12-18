#!/usr/bin/env python3
"""Program B (route26), independent encoding: full Def 2.5 classes with quantifier TYPES and (a_i,b_i) pairs,
merges only when types agree; dense LP solved by scipy HiGHS interior point. Same models as A, written separately.
bpts start: MW Lemma 5.2 class (E n^eps)^1 (A n^x)^{max(x,1)} (E x log n)^1 TS[n^{d-x}], d = 1, input exponent u."""
import sys, numpy as np
from scipy.optimize import linprog
def solve(annot, model, c, u=0.0, alpha=1.0):
    V=['d','u']; A=[]; b=[]
    def nv(name): V.append(name); return len(V)-1
    def atleast(v, lin, k=0.0):  # v >= lin + k
        A.append((dict([(v,-1.0)]+[(w,0.0) for _,w in lin]), lin, -k))
    cons=[]
    def geq(v, lin, k=0.0): cons.append((v,lin,k))
    U=1; Dv=0
    # class: list of [Q, a, b] (indices), verifier type, time index
    if model=='det': cls=[]; vt='TS'; T=Dv; rest=annot
    else:
        x=nv('x'); geq(Dv,[(1,x)]); bx=nv('b'); geq(bx,[(1,x)]); geq(bx,[(1,U)])
        if model=='bpts': cls=[['E',U,U],['A',x,bx],['E',U,U]]
        else: cls=[['A',x,bx],['E',U,U]]
        T=nv('t'); geq(T,[(1,Dv),(-1,x)]); vt='TS'; rest=annot[1:]
    for ch in rest:
        if ch=='1':
            x=nv('x'); geq(T,[(1,x)]); T2=nv('t'); geq(T2,[(1,T),(-1,x)])
            if vt=='TS':
                if not cls:
                    bx=nv('b'); geq(bx,[(1,x)]); geq(bx,[(1,U)]); cls=[['E',x,bx],['A',U,U]]
                else:
                    Q,ak,bk=cls[-1]; a2=nv('a'); geq(a2,[(1,ak)]); geq(a2,[(1,x)]); b2=nv('b'); geq(b2,[(1,bk)]); geq(b2,[(1,x)])
                    cls=cls[:-1]+[[Q,a2,b2],['A' if Q=='E' else 'E',U,bk]]
            else:  # randomized: SGL pair, first absorbed into last quantifier
                if not cls: Q='E'; cls=[['E',U,U]]; prevb=U
                Q,ak,bk=cls[-1]; nq='A' if Q=='E' else 'E'
                bx=nv('b'); geq(bx,[(1,bk)]); geq(bx,[(1,x)])
                cls=cls+[[nq,x,bx],[Q,U,bk]]
            T=T2; vt='TS'
        else:
            if not cls: return None
            Q,ak,bk=cls.pop(); bprev=cls[-1][2] if cls else U
            T2=nv('t'); geq(T2,[(c*alpha,T)]); geq(T2,[(c,bk)]); geq(T2,[(c,ak)]); geq(T2,[(c,bprev)])
            T=T2; vt='TS' if model=='det' else 'BP'
    if cls: return None
    n=len(V); M=np.zeros((len(cons),n)); r=np.zeros(len(cons))
    for i,(v,lin,k) in enumerate(cons):
        M[i,v]-=1.0
        for cf,w in lin: M[i,w]+=cf
        r[i]=-k
    obj=np.zeros(n); obj[T]=1.0
    bnds=[(1,1),(u,u)]+[(0,None)]*(n-2)
    res=linprog(obj,A_ub=M,b_ub=r,bounds=bnds,method='highs-ipm')
    return res.fun if res.status==0 else None
def cstar(annot, model, lo=1.0, hi=4.0, alpha=1.0):
    f=solve(annot,model,lo,alpha=alpha)
    if f is None or f>=1-1e-9: return None
    for _ in range(45):
        m=(lo+hi)/2; f=solve(annot,model,m,alpha=alpha)
        if f is not None and f<1-1e-9: lo=m
        else: hi=m
    return lo
if __name__=='__main__':
    for line in open(sys.argv[1]):
        model,an=line.split()[:2]; print('B',model,an,'cstar=%.8f'%(cstar(an,model) or 0),flush=True)
