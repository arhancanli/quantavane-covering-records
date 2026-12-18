# Referee 19 Dec: support geometry of Yang family Y(c,b) on TS(t) inputs (own code). U = supp P+Q, V = supp R+S, partition of [0,t).
import itertools
tsN=0; tsbad=0; ybN=0; cases=0
for t in range(2,8):
    for mask in range(1,(1<<t)-1):
        U={i for i in range(t) if mask>>i&1}; V=set(range(t))-U
        for c in range(-4*t,6*t):
            F3={c-u for u in U}; A2={c-v for v in V}
            # YB: X+Y support [0,t) u F3 an interval, disjoint; Z+W support (b+[0,t)) u (c+b-V): shift-invariant in b -> [0,t) u A2
            def adj(S): return not(S & set(range(t))) and (set(range(t))|S)==set(range(min(min(S),0),max(max(S),t-1)+1))
            if adj(F3) and adj(A2): ybN+=1
            for b in range(-4*t,6*t):
                cases+=1
                parts=[set(range(t)),F3,{b+i for i in range(t)},{c+b-v for v in V}]
                tot=sum(len(p) for p in parts); un=set().union(*parts)
                if tot==3*t and len(un)==3*t and max(un)-min(un)==3*t-1:
                    tsN+=1
                    init = U==set(range(len(U))) or U==set(range(t-len(U),t))
                    if not(abs(b)==t and init): tsbad+=1
print(f"RESULT ref_ysyb cases={cases} TS_outputs={tsN} TS_not_(|b|=t and U end-interval)={tsbad} YB_BS_outputs={ybN}")
