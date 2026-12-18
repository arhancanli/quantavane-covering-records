# Referee program part 2: 97-family DL-point (second program), Prop EB random test + reds, region scan, union-closed reds.
import itertools, random, sys
from fractions import Fraction as Q
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from r56 import *
out = open('r56b.log', 'w'); out.write('START r56b\n')
def L(p, n): return lab(p, n)
# (A) 97 families
fams = []
for k in range(3, 10):
    for l in range(3, 10): fams.append(('F%d_%d' % (k, l), cone(T(L('a', k), k - 1, 0), T(L('b', l), l - 1, 1))))
for (n1, r1), (n2, r2), (n3, r3) in itertools.product([(3, 2), (4, 3), (5, 4)], [(3, 2), (4, 3), (5, 4), (4, 2)], [(3, 2), (4, 3), (5, 4), (5, 3)]):
    fams.append(('N%d%d_%d%d_%d%d' % (n1, r1, n2, r2, n3, r3), cone(T(L('a', n1), r1, 0), cone(T(L('b', n2), r2, 1), T(L('c', n3), r3, 1)))))
import io
sink = io.StringIO(); blk_k = top_k = dl_k = 0; nonuc = 0; minbest = None; worst_pt_any = None
for name, F in fams:
    r = analyse(name, F, sink)
    nonuc += (not r['uc'])
    if r['block'] and r['block'][2] < 0: blk_k += 1
    if 'top' in r and r['top'][1] < 0: top_k += 1
    if r['pt'][2] < 0: dl_k += 1
    if minbest is None or r['pt'][1] < minbest[1]: minbest = (name, r['pt'][1], r['pt'][0], r['pt'][2], r['m'], r['n'])
out.write(sink.getvalue())
out.write('DLP97 families=%d non_uc=%d BLOCK-DL_kills=%d TOPSPLIT_kills=%d DLpoint_kills=%d min_best_point_margin=%.12f at %s (point %s, sign %d, m=%d n=%d)\n' % (
    len(fams), nonuc, blk_k, top_k, dl_k, minbest[1], minbest[0], minbest[2], minbest[3], minbest[4], minbest[5]))
# (B) Prop EB: random EQ B (cyclic-orbit closures) x random G with 0
def closure(gens):
    S = set(gens)
    while True:
        new = {a | b for a in S for b in S} - S
        if not new: return frozenset(S)
        S |= new
def randEQ(rng, pts):
    n = len(pts); gens = []
    for _ in range(rng.randint(1, 2)):
        s = [i for i in range(n) if rng.random() < 0.5] or [0]
        gens += [frozenset(pts[(i + sh) % n] for i in s) for sh in range(n)]
    return closure(gens)
def randG(rng, pts, zero=True):
    gens = [frozenset(x for x in pts if rng.random() < 0.4) for _ in range(rng.randint(1, 5))]
    G = set(closure([g for g in gens if g] or [frozenset(pts[:1])]))
    if zero: G.add(frozenset())
    return frozenset(G)
def EB(B, G):
    t = ground(B); beta = len(B); g = len(G); m = beta - 1 + g; c = Q(g, m)
    beta1 = sum(1 for b in B if next(iter(t)) in b); q1 = Q(beta1 - 1 + g, m)
    HT = vadd(lnvec(m, Q(1)), lnvec(g, -c))
    return vadd(vadd(vscale(W(G), c * c), vscale(HT, 2 * q1 - 1)), lnvec(g, -c * (1 - c)))
rng = random.Random(56019); ok = tot = red_mm = eqfail = 0
for it in range(400):
    B = randEQ(rng, L('a', rng.randint(2, 4))); G = randG(rng, L('g', rng.randint(1, 4)))
    if len(G) < 2: continue
    fr = Counter(x for b in B for x in b)
    if len(set(fr.values())) != 1: eqfail += 1; continue
    F = cone(B, G); tot += 1; assert is_uc(F)
    lv = levels(F); okL = lv[0][1] == ground(B) and trace(F, ground(B)) == B and trace(F, ground(G)) == G
    ok += (W(F) == EB(B, G)) and okL
    t = ground(B); g = len(G); m = len(B) - 1 + g; c = Q(g, m)
    red_mm += (W(F) != vadd(EB(B, G), lnvec(g, c * (1 - c))))  # drop the -c(1-c)ln g term
out.write('EB random: %d/%d exact equal (incl. L1 = U_B and traces) ; non-EQ B skipped %d ; RED (drop -c(1-c)ln g): %d/%d mismatches\n' % (ok, tot, eqfail, red_mm, tot))
# EB red 2: G without the empty set -> cone is not even defined as claimed; use (B - t) u {t u g} anyway and compare
bad = tot2 = 0
for it in range(200):
    B = randEQ(rng, L('a', rng.randint(2, 4))); G = randG(rng, L('g', rng.randint(2, 4)), zero=False)
    if frozenset() in G or len(G) < 2 or len(set(Counter(x for b in B for x in b).values())) != 1: continue
    t = ground(B); F = frozenset([b for b in B if b != t] + [t | g for g in G]); tot2 += 1
    bad += (not is_uc(F)) or (W(F) != EB(B, G))
out.write('EB RED (G without empty set): %d/%d flagged (not union-closed or formula mismatch)\n' % (bad, tot2))
# (C) region scan F_{k,l}, 3 <= k,l <= 40, closed form (EB), direct exact for k,l <= 7
cnt = 0; rows = {}; dmatch = dtot = 0
for k in range(3, 41):
    for l in range(3, 41):
        g = l + 2; m = k + g; c = Q(g, m); q1 = Q(k - 1 + g, m)
        wG = lnvec(g, Q(l - 2, l + 2)); wB = lnvec(k + 1, Q(k - 1, k + 1))
        HT = vadd(lnvec(m, Q(1)), lnvec(g, -c)); w = vadd(vadd(vscale(wG, c * c), vscale(HT, 2 * q1 - 1)), lnvec(g, -c * (1 - c)))
        if k <= 7 and l <= 7:
            dtot += 1; dmatch += W(cone(T(L('a', k), k - 1, 0), T(L('b', l), l - 1, 1))) == w
        if sign(vadd(w, wB, -1)) < 0 and sign(vadd(w, wG, -1)) < 0: cnt += 1; rows.setdefault(k, []).append(l)
out.write('REGION killers 3<=k,l<=40: %d ; direct==closed %d/%d\n' % (cnt, dmatch, dtot))
for k in sorted(rows)[:6]: out.write('   k=%d: l=%s\n' % (k, rows[k]))
out.write('   diagonal killers k<=40: %s\n' % [k for k in range(3, 41) if k in rows and k in rows[k]])
# (D) union-closed reds
a, b = L('a', 4), L('b', 6); Fs = cone(T(a, 3, 0), T(b, 5, 1))
r1 = Fs - {frozenset(a)}; r2 = Fs | {frozenset(['a0', 'b0'])}; r3 = Fs - {frozenset(a) | frozenset(b)}
out.write('UC: F*=%s ; RED F*-[4]=%s ; RED F*+{a0,b0}=%s ; RED F*-top=%s\n' % (is_uc(Fs), is_uc(r1), is_uc(r2), is_uc(r3)))
out.write('RESULT r56b done\n'); out.close()
