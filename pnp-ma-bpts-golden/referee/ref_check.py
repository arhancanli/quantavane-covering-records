#!/usr/bin/env python3
"""Referee's independent checker (internal referee, 18 Dec 2026). Written from MW arXiv 2012.00330v2 rules, not from check_cert.py.
State: prefix = tuple of (quant, a, b); verifier kind 'DET'|'RAND'; verifier exponent t. All Fractions.
Rules (MW Def 2.14): R2 = Cor 2.8 (needs DET, >=1 block); R4 = Cor 2.11 (needs RAND, >=1 block; SGL first quantifier
absorbed into last block, so the last block keeps (a,b) since n^{o(1)} bits); SLOW = Lemma 5.1 (assumption E.BPTIME[n] in BPTS[n^c];
removes last block; TS verifier allowed since TS in BPTS); output verifier RAND.
Mode 'hand': rebuild the chain of the claim from scratch (start S(eps,d/2,d/2); m rounds R_j; final slowdown) and
compare step-by-step with a certificate if given. Mode 'replay': replay a cert's annotation with these rules."""
import sys, json
from fractions import Fraction as F
ONE=F(1)
def neg(q): return 'A' if q=='E' else 'E'
class St:
    def __init__(s,pre,kind,t): s.pre=list(pre); s.kind=kind; s.t=t
def R2(s,x):
    assert s.kind=='DET' and s.pre, 'R2 precondition'
    assert 0<x<s.t, 'R2 range x=%s t=%s'%(x,s.t)
    q,a,b=s.pre[-1]; s.pre[-1]=(q,max(a,x),max(b,x)); s.pre.append((neg(q),F(0),b)); s.t-=x
def R4(s,x):
    assert s.kind=='RAND' and s.pre, 'R4 precondition'
    assert 0<x<s.t, 'R4 range'
    q,a,b=s.pre[-1]; s.pre.append((neg(q),x,max(b,x))); s.pre.append((q,F(0),b)); s.t-=x; s.kind='DET'
def SLOW(s,c):
    assert s.pre, 'SLOW precondition'
    q,a,b=s.pre.pop(); bp=s.pre[-1][2] if s.pre else ONE
    s.t=c*max(s.t,b,a,bp); s.kind='RAND'
def orderly(s): return all(a<=b for _,a,b in s.pre)
def start(d,y,eps): return St([('E',eps,max(eps,ONE)),('A',y,max(y,ONE)),('E',F(0),ONE)],'DET',d-y)
def hand(c,j,m,d,eps=F(1,1000)):
    s=start(d,d/2,eps); xs=[d/2]; an='1'
    SLOW(s,c); SLOW(s,c); an+='00'
    assert len(s.pre)==1 and s.t==c*c*d/2
    Sj=sum(c**(1-i) for i in range(1,j+1))+c**(1-j)
    for r in range(m):
        T=s.t; x1=T/Sj
        R4(s,x1); xs.append(x1); an+='1'
        for i in range(2,j+1):
            x=x1*c**(1-i); R2(s,x); xs.append(x); an+='1'
        assert s.t==x1*c**(1-j), 'verifier after speedups'
        for _ in range(j+1): SLOW(s,c); an+='0'
        assert len(s.pre)==1 and s.pre[0][0]=='E', 'back at height 1 under Merlin'
        assert s.t==c*c*x1, 'round output c^2 x1 (needs x_i>=1): got %s'%(s.t/x1)
        assert orderly(s)
    SLOW(s,c); an+='0'
    assert not s.pre
    return an,xs,s.t
def replay(cert):
    c=F(cert['c']); d=F(cert['d']); eps=F(cert.get('eps','1/1000')); xs=[F(v) for v in cert['x']]; an=cert['annotation']
    s=start(d,xs[0],eps); k=1; mx=F(0); minx=None
    for ch in an[1:]:
        if ch=='1':
            x=xs[k]; k+=1; minx=x if minx is None else min(minx,x)
            (R4 if s.kind=='RAND' else R2)(s,x)
        else: SLOW(s,c)
        if not orderly(s): return 'FAIL orderly'
    assert k==len(xs) and not s.pre
    return ('CONTRA' if s.t<d else 'NOCONTRA')+' ratio=%.9f min_x=%.4g'%(float(s.t/d),float(minx))
if __name__=='__main__':
    if sys.argv[1]=='hand':
        c=F(sys.argv[2]); j=int(sys.argv[3]); m=int(sys.argv[4]); d=F(sys.argv[5])
        an,xs,fin=hand(c,j,m,d)
        msg='HAND c=%s j=%d m=%d ratio=%.9f %s len=%d minx=%.4g'%(c,j,m,float(fin/d),'CONTRA' if fin<d else 'NOCONTRA',len(an),float(min(xs)))
        if len(sys.argv)>6:
            cert=json.load(open(sys.argv[6])); same=(cert['annotation']==an and [F(v) for v in cert['x']]==xs)
            msg+=' cert_identical=%s'%same
        print('RESULT',msg)
    else:
        for f in sys.argv[2:]:
            try: r=replay(json.load(open(f)))
            except AssertionError as e: r='FAIL '+str(e)
            print('RESULT replay',f.split('/')[-1],r)
