import itertools, subprocess, sys
R0 = 21322721
def types():
    for t0 in range(3):
        for t1 in range(3):
            for t2 in range(3):
                if (t0,t1,t2)!=(0,0,0): yield (t0,t1,t2)
idx = {t: t[0]*9+t[1]*3+t[2]-1 for t in types()}
sw = {0:0,1:2,2:1}
orb = set()
for perm in itertools.permutations(range(3)):
    for m in range(8):
        for comp in (0,1):
            r2 = 0
            for t,i in idx.items():
                t2 = tuple(t[perm[k]] for k in range(3))
                t2 = tuple(sw[t2[k]] if (m>>k)&1 else t2[k] for k in range(3))
                r2 |= (((R0>>i)&1) ^ comp) << idx[t2]
            orb.add(r2)
orb = sorted(orb)
print("ORBIT size", len(orb), "contains R0", R0 in orb)
out = subprocess.run(["./ref_k7","omega"]+[str(r) for r in orb], capture_output=True, text=True).stdout.split("\n")
bad = [l for l in out if l and not l.endswith("c1=6 c0=6")]
print("orbit omega lines", len([l for l in out if l]), "not (6,6):", len(bad))
open("orbit_rules.txt","w").write("\n".join(map(str,orb))+"\n")
print("RESULT orbit size=%d all66=%s" % (len(orb), len(bad)==0))
