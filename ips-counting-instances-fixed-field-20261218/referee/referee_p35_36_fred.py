# Red-vacuity check for the Frobenius red in referee_p35_36.py: a red counts only when the broken certificate differs.
import sys, random, types
src = open('referee_p35_36.py').read().split("def main():")[0]
m = types.ModuleType('m'); m.__dict__['sys'] = sys; sys.argv = ['x']; exec(src, m.__dict__)
rng = random.Random(20261218); ap = caught = vac = 0
for it in range(240):
    p = [2, 3, 5][it % 3]; n = rng.randint(2, 4); Rg = m.R(p, n)
    C = m.rand_circ(rng, n, p, 3); P, e = m.frob(Rg, C); Pb, eb = m.frob(Rg, C, broken=True)
    if all(not Rg.sub(a, b) for a, b in zip(e, eb)): vac += 1; continue
    ap += 1; caught += 1 if Rg.sub(Rg.certsum(eb), Rg.sub(Rg.pw(P, p), P)) else 0
print(f"RESULT F_red applicable={ap} caught={caught} vacuous(broken==correct)={vac}")
