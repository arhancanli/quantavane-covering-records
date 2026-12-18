# Diagnose the non-flagged EB reds: are they all degenerate (|B| = 1)?
import os, sys, random; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'r56b.py')).read().split('# (B)')[1].split('\n',1)[1].split('rng = random')[0])
from r56 import *
rng = random.Random(56019); a = b = 0
for it in range(400):
    B = randEQ(rng, lab('a', rng.randint(2, 4))); G = randG(rng, lab('g', rng.randint(1, 4)))
    if len(G) < 2: continue
    t = ground(B); g = len(G); m = len(B) - 1 + g; c = Q(g, m)
    if W(cone(B, G)) == vadd(EB(B, G), lnvec(g, c * (1 - c))): a += 1; b += (len(B) == 1)
print('drop-term matches', a, 'of which |B|=1:', b)
