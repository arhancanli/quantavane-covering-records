#!/usr/bin/env python3
"""Program A (route26): Williams-style alternation-trading proof LP (b-only encoding, HiGHS float LP).
Models:
  det   : assume NTIME[n] in TS[n^c]; start TS[n^1]; rules Lemma 2.7 / Cor 2.8 (speedup), Cor 2.12 (slowdown, alpha generic);
          end TS[n^d'], contradiction iff d' < 1 (Wil13 Lemma 3.1 / MW Thm 2.15).
  bpts  : assume E.BPTIME[n] in BPTS[n^c] (MW Lemma 5.1); start S = (E n^eps)^u (A n^x1)^{max(x1,u)} (E log)^u TS[n^{1-x1}]
          (MW Lemma 5.2 form); speedups: Cor 2.8 on a TS verifier, Cor 2.11 on a BPTS verifier; slowdown Lemma 5.1 -> BPTS;
          end BPTS[n^d'], contradiction iff d' < 1.
  bpbp  : INVENT (conditional): start BP.(A n^x1)(E log)TS[n^{1-x1}] (BP over n^{o(1)} bits is removed for free), else as bpts.
Annotation: string over {1,0}; for bpts/bpbp the start class counts as the first '1'.
RED flags: red_speed2 (speedup gives T >= t-2x), red_noprev (slowdown drops b_{k-1}).
"""
import sys, json, math
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def build(annot, model, c, alpha=1.0, U=0.0, red=None):
    rows=[]; rhs=[]; nv=[0]; bounds=[]
    def var(lo=0.0, hi=None):
        nv[0]+=1; bounds.append((lo,hi)); return nv[0]-1
    def ge(v, terms, const=0.0):   # v >= sum cf*w + const  ->  sum cf*w - v <= -const
        d={}
        for cf,w in terms: d[w]=d.get(w,0.0)+cf
        d[v]=d.get(v,0.0)-1.0
        rows.append(d); rhs.append(-const)
    D=var(1.0,1.0); Uv=var(U,U)
    xs=[]
    def speed_det(blocks,T):
        x=var(); xs.append(x); ge(T,[(1.0,x)])           # x <= T
        if not blocks:
            B=var(); ge(B,[(1.0,x)]); ge(B,[(1.0,Uv)]); blocks=[B,Uv]
        else:
            bk=blocks[-1]; B=var(); ge(B,[(1.0,bk)]); ge(B,[(1.0,x)]); blocks=blocks[:-1]+[B,bk]
        T2=var(); ge(T2,[(1.0,T),(-2.0 if red=='red_speed2' else -1.0,x)]); return blocks,T2
    def speed_rand(blocks,T):
        x=var(); xs.append(x); ge(T,[(1.0,x)])
        if not blocks:
            B=var(); ge(B,[(1.0,x)]); ge(B,[(1.0,Uv)]); blocks=[Uv,B,Uv]
        else:
            bk=blocks[-1]; B=var(); ge(B,[(1.0,bk)]); ge(B,[(1.0,x)]); blocks=blocks+[B,bk]
        T2=var(); ge(T2,[(1.0,T),(-2.0 if red=='red_speed2' else -1.0,x)]); return blocks,T2
    def slow(blocks,T):
        bk=blocks[-1]; bp=blocks[-2] if len(blocks)>1 else Uv
        T2=var(); ge(T2,[(c*alpha,T)]); ge(T2,[(c,bk)])
        if red!='red_noprev': ge(T2,[(c,bp)])
        return blocks[:-1],T2
    if model=='det':
        blocks=[]; T=D; vt='TS'; rest=annot
    else:
        x1=var(); xs.append(x1); ge(D,[(1.0,x1)])
        B=var(); ge(B,[(1.0,x1)]); ge(B,[(1.0,Uv)])
        blocks=[Uv,B,Uv] if model=='bpts' else [B,Uv]
        T=var(); ge(T,[(1.0,D),(-1.0,x1)]); vt='TS'; rest=annot[1:]
    for ch in rest:
        if ch=='1':
            if vt=='TS': blocks,T=speed_det(blocks,T)
            else: blocks,T=speed_rand(blocks,T)
            vt='TS'
        else:
            if not blocks: return None
            blocks,T=slow(blocks,T); vt='TS' if model=='det' else 'BP'
    if blocks: return None
    n=nv[0]; r=[];cc=[];vv=[]
    for i,d in enumerate(rows):
        for k,v in d.items(): r.append(i); cc.append(k); vv.append(v)
    A=coo_matrix((vv,(r,cc)),shape=(len(rows),n)).tocsr()
    obj=np.zeros(n); obj[T]=1.0
    return obj,A,np.array(rhs),bounds,T,xs

def opt(annot, model, c, **kw):
    b=build(annot,model,c,**kw)
    if b is None: return None
    obj,A,rhs,bounds,T,xs=b
    res=linprog(obj,A_ub=A,b_ub=rhs,bounds=bounds,method='highs')
    if res.status!=0: return None
    return res.fun,[res.x[i] for i in xs]

def cstar(annot, model, lo=1.0, hi=4.0, tol=1e-10, **kw):
    # largest c with opt(c) < 1  (opt nondecreasing in c)
    o=opt(annot,model,lo,**kw)
    if o is None or o[0]>=1-1e-12: return None
    while hi-lo>tol:
        m=(lo+hi)/2; o=opt(annot,model,m,**kw)
        if o is not None and o[0]<1-1e-12: lo=m
        else: hi=m
    return lo

def gen(L, model):
    """all valid annotations of exact length L"""
    out=[]
    def rec(s,h,vt):
        if len(s)==L:
            if h==0: out.append(s)
            return
        rem=L-len(s)
        if h>rem: return
        # speedup
        if vt=='TS': nh=h+(2 if (h==0 and model=='det') else 1)
        else: nh=h+(3 if (h==0 and model=='bpts') else (2 if h==0 else 2))
        if nh<=rem-1: rec(s+'1',nh,'TS')
        if h>0: rec(s+'0',h-1,'TS' if model=='det' else 'BP')
    if model=='det': rec('1',2,'TS')
    elif model=='bpts': rec('1',3,'TS')
    else: rec('1',2,'TS')
    return out

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='one':   # one <model> <annot> [alpha] [red]
        model,an=sys.argv[2],sys.argv[3]; alpha=float(sys.argv[4]) if len(sys.argv)>4 else 1.0
        red=sys.argv[5] if len(sys.argv)>5 else None
        cs=cstar(an,model,alpha=alpha,red=red); print('RESULT one',model,an,alpha,red,'cstar=%.10f'%cs if cs else cs)
    elif mode=='enum':  # enum <model> <Lmax> [red]
        model=sys.argv[2]; Lmax=int(sys.argv[3]); red=sys.argv[4] if len(sys.argv)>4 else None
        print('START enum',model,Lmax,red,flush=True); best=1.0; bestan=None
        for L in range(3,Lmax+1):
            an_list=gen(L,model); bL=None; nimp=0
            for an in an_list:
                o=opt(an,model,best+1e-9,red=red)
                if o is None or o[0]>=1-1e-12: continue
                cs=cstar(an,model,lo=best,red=red)
                if cs and cs>best+1e-12: best=cs; bestan=an; nimp+=1
            print('LEN',L,'n=%d'%len(an_list),'best=%.10f'%best,bestan,flush=True)
        print('RESULT enum',model,Lmax,red,'best=%.10f'%best,bestan,flush=True)
