# Parse Wang-Zhu arXiv 2506.20296v3 Table 1 (BS(42,41), BS(43,42), BS(44,43)) from the PDFKit text dump.
import re,sys
L=open('lit/2506.20296v3.txt').read().split('\n')[291:318]
cur=None; seqs={}; key=None
for l in L:
    m=re.search(r'BS\((\d+),(\d+)\)',l)
    if m: cur=int(m.group(2)); seqs[cur]={}
    m2=re.search(r'([XYZW])=',l)
    if m2: key=m2.group(1); l=l[m2.end():]; seqs[cur][key]=''
    elif not re.fullmatch(r'[\s+−-]+',l): continue
    seqs[cur][key]+=''.join('+' if c=='+' else '-' for c in l if c in '+−-')
with open('out/wz_frontier.txt','w') as f:
    for n,d in seqs.items():
        print(n,[len(d[k]) for k in 'XYZW'])
        f.write(f"{n} {d['X']} {d['Y']} {d['Z']} {d['W']}\n")
