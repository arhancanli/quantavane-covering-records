# A-18 FACTORY D4(A): all 2-output local product rules over q-state cyclotomic seeds, q1,q2 in {2,3,4}.
# GENERATE every rule F:(Sigma1+E)x(Sigma2+E)-(E,E)->{R,B}; KILL by the multiplicative templates
# (K0 fibre, K1 clique x clique, K2 clique x disjoint-clique fibres; singleton classes suffice, unions are implied);
# survivors = rules that can only be non-multiplicative; canonical under output swap + cyclic class shifts;
# STAGE 1 exact mono clique numbers on small cyclotomic seeds, STAGE 2 top survivors on larger seeds.
import numpy as np, itertools, json, random, sys, time, resource
def mcq(adj, P):
    best=[0]
    def expand(r, P):
        order=[]; bounds=[]; Q=P; col=0
        while Q:
            col+=1; avail=Q
            while avail:
                low=avail & -avail; v=low.bit_length()-1
                avail &= ~adj[v]; avail &= ~low; Q &= ~low
                order.append(v); bounds.append(col)
        for i in range(len(order)-1,-1,-1):
            if r+bounds[i] <= best[0]: return
            v=order[i]; NP=P & adj[v]
            if NP: expand(r+1, NP)
            elif r+1>best[0]: best[0]=r+1
            P &= ~(1<<v)
    expand(0,P); return best[0]
def cyc(p,q):
    g=next(g for g in range(2,p) if all(pow(g,(p-1)//f,p)!=1 for f in range(2,p) if (p-1)%f==0 and all(f%d for d in range(2,f))))
    ind={pow(g,i,p):i for i in range(p-1)}
    assert ind[p-1]%q==0, (p,q)          # -1 in the index-q subgroup: symmetric classes
    return [[-1 if x==y else ind[(x-y)%p]%q for y in range(p)] for x in range(p)]
def inputs(q1,q2):
    L=[(x,y) for x in [-1]+list(range(q1)) for y in [-1]+list(range(q2)) if (x,y)!=(-1,-1)]
    return L,{v:i for i,v in enumerate(L)}
def kill(q1,q2):
    L,ix=inputs(q1,q2); n=len(L); R=np.arange(1<<n,dtype=np.uint32)
    bit=lambda i:((R>>np.uint32(i))&np.uint32(1)).astype(np.uint8)
    alive=np.ones(1<<n,dtype=bool)
    def const(ids):
        b0=bit(ids[0]); m=np.ones(1<<n,dtype=bool)
        for i in ids[1:]: m&=(bit(i)==b0)
        return m,b0
    m,_=const([ix[(-1,y)] for y in range(q2)]); alive&=~m        # K0x
    m,_=const([ix[(x,-1)] for x in range(q1)]); alive&=~m        # K0y
    for a in range(q1):
        for b in range(q2):
            m,_=const([ix[(-1,b)],ix[(a,-1)],ix[(a,b)]]); alive&=~m   # K1
    for a in range(q1):                                           # K2x: row a constant = F(E,b) some b
        m,c=const([ix[(a,y)] for y in range(q2)])
        hit=np.zeros(1<<n,dtype=bool)
        for b in range(q2): hit|=(bit(ix[(-1,b)])==c)
        alive&=~(m&hit)
    for b in range(q2):
        m,c=const([ix[(x,b)] for x in range(q1)])
        hit=np.zeros(1<<n,dtype=bool)
        for a in range(q1): hit|=(bit(ix[(a,-1)])==c)
        alive&=~(m&hit)
    S=R[alive]; del R,alive
    # canonical: output swap x cyclic shifts of class labels
    full=np.uint32((1<<n)-1); best=S.copy()
    for s1 in range(q1):
        for s2 in range(q2):
            perm=[ix[((x+s1)%q1 if x>=0 else -1,(y+s2)%q2 if y>=0 else -1)] for (x,y) in L]
            T=np.zeros_like(S)
            for i,pi in enumerate(perm): T|=((S>>np.uint32(pi))&np.uint32(1))<<np.uint32(i)
            best=np.minimum(best,T); best=np.minimum(best,T^full)
    return n, int(len(S)), np.unique(best)
def product(rule,L,ix,M1,M2):
    p1,p2=len(M1),len(M2); N=p1*p2
    rb=[(rule>>i)&1 for i in range(len(L))]
    red=[0]*N; blue=[0]*N
    for u in range(N):
        x,y=divmod(u,p2); r=0; bl=0
        for v in range(N):
            if v==u: continue
            x2,y2=divmod(v,p2)
            if rb[ix[(M1[x][x2],M2[y][y2])]]: r|=1<<v
            else: bl|=1<<v
        red[u]=r; blue[u]=bl
    full=(1<<N)-1
    return mcq(red,full), mcq(blue,full)
def rand_omega(N,trials,seed):
    rng=random.Random(seed); out=[]
    for t in range(trials):
        A=[0]*N
        for i in range(N):
            for j in range(i+1,N):
                if rng.random()<.5: A[i]|=1<<j; A[j]|=1<<i
        B=[((1<<N)-1)^A[i]^(1<<i) for i in range(N)]
        out.append(max(mcq(A,(1<<N)-1),mcq(B,(1<<N)-1)))
    return out
if __name__=='__main__':
    SEED1={2:13,3:13,4:17}; SEED2={2:29,3:19,4:41}
    print('START factory D4', time.strftime('%H:%M:%S'), flush=True)
    G=0; Stot=0; report={}
    for q1,q2 in [(2,2),(2,3),(3,3),(2,4),(3,4),(4,4)]:
        t0=time.time(); n,s,canon=kill(q1,q2); G+=1<<n; Stot+=s
        L,ix=inputs(q1,q2)
        M1=cyc(SEED1[q1],q1); M2=cyc(SEED1[q2],q2); N=len(M1)*len(M2)
        cl=list(map(int,canon)); random.Random(7).shuffle(cl); cap=1500; tested=cl[:cap]
        res=[]
        for r in tested:
            wr,wb=product(r,L,ix,M1,M2); res.append((max(wr,wb),wr+wb,r))
        res.sort()
        ref=rand_omega(N,3,q1*10+q2)
        report[(q1,q2)]=dict(rules=1<<n,survivors=s,canonical=len(cl),stage1_tested=len(tested),N1=N,rand_omega=ref,best=res[:8],worst=res[-1:] if res else [])
        print('pair',q1,q2,'rules',1<<n,'survivors',s,'canonical',len(cl),'tested',len(tested),'N',N,'best',res[:3],'rand',ref,'secs',round(time.time()-t0),
              'maxrss_MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//2**20,flush=True)
        # stage 2: top 6 on larger second seed
        M2b=cyc(SEED2[q2],q2); N2=len(M1)*len(M2b); st2=[]
        for om,sm,r in res[:6]:
            wr,wb=product(r,L,ix,M1,M2b); st2.append((max(wr,wb),wr+wb,r))
        ref2=rand_omega(N2,2,q1*100+q2)
        report[(q1,q2)]['stage2']=dict(N=N2,res=st2,rand=ref2)
        print('stage2',q1,q2,'N',N2,st2,'rand',ref2,flush=True)
    json.dump({str(k):v for k,v in report.items()},open('factory_survivors.json','w'))
    print('RESULT factory D4 generated=%d survivors=%d (template survivors, not results)'%(G,Stot),flush=True)
