# A-20: the 16 rules of uniq.c (no mono K7 in either colour, all 2^26 rules) = the orbit of 21322721 under the 96-element group
import itertools, re
def decode(r): return {(a, b, c): (r >> (a * 9 + b * 3 + c - 1)) & 1 for a in range(3) for b in range(3) for c in range(3) if (a, b, c) != (0, 0, 0)}
def encode(F): return sum(v << (k[0] * 9 + k[1] * 3 + k[2] - 1) for k, v in F.items())
def act(F, perm, sw, fl):
    return {tuple((3 - q) if (q and (sw >> i) & 1) else q for i, q in enumerate([k[perm[i]] for i in range(3)])): v ^ fl for k, v in F.items()}
orb = {encode(act(decode(21322721), p, sw, fl)) for p in itertools.permutations(range(3)) for sw in range(8) for fl in range(2)}
surv = {int(l.split()[1]) for l in open('logs/uniq.out') if l.startswith('SURV')}
print('RESULT orbit_check orbit=%d survivors=%d equal=%s all_omega_66=%s' % (len(orb), len(surv), orb == surv, all(l.split()[2:] == ['6', '6'] for l in open('logs/uniq.out') if l.startswith('SURV'))))
