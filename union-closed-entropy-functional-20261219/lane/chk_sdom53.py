# UC-53 S-DOM, program 2 (numpy popcount over the chk53 masks; independent size/tail code)
import sys, numpy as np
Z = np.load(sys.argv[1])
for key in sorted(Z.files):
    n = int(key[1:]); A = Z[key]; N = 1 << n
    bits = ((A[:, None] >> np.arange(N, dtype=np.uint64)[None, :]) & np.uint64(1)).astype(np.int8)   # family x subset
    size = np.array([bin(T).count('1') for T in range(N)])
    prof = np.stack([(bits[:, size == s]).sum(1) for s in range(n + 1)], 1)                      # size profile
    low = np.cumsum(prof, 1); high = np.cumsum(prof[:, ::-1], 1)[:, ::-1]                         # #<=t, #>=t
    worst = np.min(np.stack([high[:, n - t] - low[:, t] for t in range((n + 1) // 2)], 1), 1) if n > 1 else np.zeros(len(A))
    print(f'CHK-SDOM {key}: {len(A)} families, fails {int((worst < 0).sum())}')
print('RESULT chk_sdom53 done')
