# Second independent checker (different method): sum_k conv(X_k, reverse(X_k)) must equal (4n+2) * delta_0 exactly (integer
# polynomial identity |A|^2+|B|^2+|C|^2+|D|^2 = 4n+2 on the unit circle), plus an FFT spectral check on 4096 points.  Reds: flip -> FAIL.
import sys, numpy as np
def chk(n,S):
    if [len(s) for s in S]!=[n+1,n+1,n,n]: return False
    tot=np.zeros(2*n+1,dtype=np.int64)
    for s in S:
        c=np.convolve(s,s[::-1]); off=(len(tot)-len(c))//2; tot[off:off+len(c)]+=c
    d=np.zeros_like(tot); d[n]=4*n+2
    spec=sum(np.abs(np.fft.fft(s,4096))**2 for s in S)
    return bool((tot==d).all()) and bool(np.allclose(spec,4*n+2))
ok=bad=red=0
for l in open(sys.argv[1]):
    p=l.split(); n=int(p[0]); S=[np.array([1 if c=='+' else -1 for c in x],dtype=np.int64) for x in p[1:5]]
    if chk(n,S):
        ok+=1; S[(ok)%4][(3*ok)%len(S[ok%4])]*=-1; red+=chk(n,S)
    else: bad+=1
print(f"VERIFY2 {sys.argv[1]} ok={ok} bad={bad} reds_not_failing={red}")
