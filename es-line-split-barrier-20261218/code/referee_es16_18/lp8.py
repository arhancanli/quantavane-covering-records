import sys; sys.argv=['x']
exec(open('lp.py').read().split('table(5,6)')[0])
rows=[l.strip() for l in open("s5_N8.txt")]
print("START lp8",len(rows),flush=True)
best=-1;arg=None;over=0
for s in rows:
    v,_=tstar(8,sig_orient(8,s),5)
    if v>1+1e-9: over+=1
    if v>best: best,arg=v,s
_,(lo,hi,ms)=tstar(8,sig_orient(8,arg),5,exact=True)
print(f"RESULT lp8 n=5 N=8 sets={len(rows)} float_t*>1:{over} max_t*={best:.9f} argmax exact lo={lo} hi={hi}",flush=True)
