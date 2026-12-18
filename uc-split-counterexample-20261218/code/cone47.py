# the cone family C(k) = {emptyset, {x}} u {x u S : S subset [k], |S| >= k-1}  (m = k + 3) and relatives: SPLIT / DL per point
import sys, math; sys.path.insert(0, __file__.rsplit('/', 1)[0]); import fac47 as Fm
for k in [int(a) for a in sys.argv[1:]]:
    x = 1 << k; full = x - 1
    F = sorted({0, x, x | full} | {x | (full & ~(1 << i)) for i in range(k)}); n = k + 1
    o = Fm.evaluate(F, n); i = 4   # Shannon r = 1
    print('k=%d m=%d OW %.6f SPLIT-EXIST %.6f DL-EXIST %.6f EITHER-EXIST %.6f | Hart OW %.6f Hart SPLIT-EXIST %.6f Hart DL-EXIST %.6f' % (
        k, len(F), o[i, 0, 0, 0], o[i, 0, 1, 0], o[i, 0, 2, 0], o[i, 0, 3, 0], o[3 * 8 + 4, 0, 0, 0], o[3 * 8 + 4, 0, 1, 0], o[3 * 8 + 4, 0, 2, 0]), flush=True)
