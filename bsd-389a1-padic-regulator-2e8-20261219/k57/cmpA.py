import sys
A={l.split()[0]:l.split() for l in open(sys.argv[1])}
B={l.split()[0]:l.split() for l in open(sys.argv[2])}
agree=dis=skip=0;bad=[]
for p,b in B.items():
    if p not in A: continue
    a=A[p]
    if b[2]=='F': skip+=1; bad.append(('F',p,b)); continue
    if a[1]!=b[1] or a[2]!=b[2]: bad.append((p,a[:3],b[:3])); dis+=1; continue
    if a[2]=='O':
        if a[3:7]==b[3:7]: agree+=1
        else: dis+=1; bad.append((p,a[3:7],b[3:7]))
    else: agree+=1
print(sys.argv[2],'agree',agree,'disagree',dis,'F',skip, bad[:3])
