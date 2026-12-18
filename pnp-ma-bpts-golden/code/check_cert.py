#!/usr/bin/env python3
"""Program C (route26): exact rational replay of an alternation-trading proof certificate (independent of A and B).
Literal MW (arXiv 2012.00330) rules: Thm 2.10 / Cor 2.11 (randomized speedup), Lemma 2.7 / Cor 2.8 (speedup),
Lemma 5.1 (randomized slowdown, assumption E.BPTIME[n] in BPTS[n^c]) or Cor 2.12 (det slowdown).
Class = list of blocks [Q, a, b] (exponents of guessed bits a and passed bits b), verifier type, verifier time t.
Certificate JSON: {model, c, d, eps, annotation, x:[...]} (all rationals as strings). Input length n^1.
Checks: every speedup has 0 < x < t; final class has no blocks; final time d' < d. Prints RESULT line."""
import sys, json
from fractions import Fraction as F
def replay(cert):
    model=cert['model']; c=F(cert['c']); d=F(cert['d']); eps=F(cert.get('eps','1/1000'))
    xs=[F(v) for v in cert['x']]; an=cert['annotation']; ONE=F(1)
    xi=iter(xs)
    if model=='det': cls=[]; t=d; vt='TS'; rest=an
    else:  # MW Lemma 5.2 start: (E n^eps)^1 (A n^x)^{max(x,1)} (E x log n)^1 TS[n^{d-x}]
        x=next(xi); assert 0<x<d, 'x1 range'
        cls=[['E',eps,max(ONE,eps)],['A',x,max(x,ONE)],['E',F(0),ONE]]; t=d-x; vt='TS'; rest=an[1:]
    steps=0
    for ch in rest:
        steps+=1
        if ch=='1':
            x=next(xi)
            if not (0<x<t): return 'FAIL speedup range at step %d: x=%s t=%s'%(steps,x,t)
            if vt=='TS':
                if not cls: cls=[['E',x,max(x,ONE)],['A',F(0),ONE]]
                else:
                    Q,a,b=cls[-1]; cls[-1]=[Q,max(a,x),max(b,x)]; cls.append(['A' if Q=='E' else 'E',F(0),b])
            else:
                if model=='det': return 'FAIL randomized speedup in det model'
                if not cls: cls=[['E',F(0),ONE]]   # SGL outer quantifier (Thm 2.10)
                Q,a,b=cls[-1]   # SGL first quantifier absorbed into Q (same type chosen)
                cls.append(['A' if Q=='E' else 'E',x,max(b,x)]); cls.append([Q,F(0),b])
            t=t-x; vt='TS'
        elif ch=='0':
            if not cls: return 'FAIL slowdown with no quantifier at step %d'%steps
            Q,a,b=cls.pop(); bprev=cls[-1][2] if cls else ONE
            t=c*max(t,b,a,bprev); vt='TS' if model=='det' else 'BP'
        else: return 'FAIL bad char'
        # orderly check (Lemma 2.17)
        for Q,a,b in cls:
            if a>b: return 'FAIL not orderly'
    if cls: return 'FAIL blocks remain'
    if next(xi,None) is not None: return 'FAIL unused x'
    return ('OK' if t<d else 'NOCONTRA')+' final=%s d=%s ratio=%.9f steps=%d'%(float(t),float(d),float(t/d),steps)
if __name__=='__main__':
    for f in sys.argv[1:]:
        cert=json.load(open(f)); print('RESULT check',f.split('/')[-1],cert['model'],'c=%s'%cert['c'],replay(cert),flush=True)
