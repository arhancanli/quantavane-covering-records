# K-57: compare Program 2 (k57_jac SAMPLE lines) with Program 1 (k53_eds, a_p from PARI ellap) on the same primes.
import sys, glob, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'k56'))
import k56_lib as L
pari, E = L.pari_setup()
S = {}
for f in sorted(glob.glob(sys.argv[1])):
    for ln in open(f):
        if ln.startswith('SAMPLE'):
            _, p, a, h1, h2, h3, D = ln.split(); S[int(p)] = (int(a), int(h1), int(h2), int(h3), int(D))
pairs = [(p, int(pari.ellap(E, p))) for p in sorted(S)]
apdis = [p for p, a in pairs if a != S[p][0]]
A = L.run_A(pairs)
agree = sum(1 for p in S if p in A and A[p][0] == 'O' and tuple(A[p][1:]) == S[p][1:])
bad = [p for p in S if not (p in A and A[p][0] == 'O' and tuple(A[p][1:]) == S[p][1:])]
print('RESULT k57cmpA samples=%d ap_PARI_disagree=%d heights_D_agree=%d disagree=%d first_bad=%s' % (len(S), len(apdis), agree, len(bad), bad[:3]))
