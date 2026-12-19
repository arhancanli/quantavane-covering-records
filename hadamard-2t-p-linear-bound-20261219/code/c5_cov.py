# Program 1 (C-5): covering certificates for S2 = {2^a 10^b 26^c} via exact 3D lattice reduction (python-flint LLL).
# Lattice L = {(b, c, b*th + c*ph - m)}, th = log2 10, ph = log2 26, det 1. For a unimodular basis v_i = (b_i, c_i, m_i):
# every x has b in [0, Bt], c in [0, Ct] (Bt = sum|b_i|, Ct = sum|c_i|) and integer m with b th + c ph - m - x in [0, Et],
# Et = sum |e_i|, e_i = b_i th + c_i ph + m_i.  Level threshold Y = Bt*th + Ct*ph; drop delta = -log2(1 - 2^-Et).
import sys, json, time, mpmath as mp, flint
BMAX = float(sys.argv[1]); OUT = sys.argv[2]
mp.mp.prec = int(3*BMAX) + 400
TH = mp.log(10)/mp.log(2); PH = mp.log(26)/mp.log(2)
betas = [i/4 for i in range(4, 4*256+1)] + [float(i) for i in range(257, int(BMAX)+1)]
betas = [x for x in betas if x <= BMAX]
t0 = time.time(); n = 0
with open(OUT, 'w') as f:
    for beta in betas:
        W = 2**40
        Q = int(mp.nint(mp.mpf(2)**(40 + 3*beta)))
        thQ = int(mp.nint(TH*Q)); phQ = int(mp.nint(PH*Q))
        M = flint.fmpz_mat([[W, 0, thQ], [0, W, phQ], [0, 0, Q]]).lll()
        rows = []
        for i in range(3):
            r0, r1, r2 = int(M[i,0]), int(M[i,1]), int(M[i,2])
            b, c = r0 // W, r1 // W
            assert b*W == r0 and c*W == r1
            m3, rem = divmod(r2 - b*thQ - c*phQ, Q); assert rem == 0
            rows.append((b, c, m3))
        (a1,a2,a3),(b1,b2,b3),(c1,c2,c3) = rows
        det = a1*(b2*c3-b3*c2) - a2*(b1*c3-b3*c1) + a3*(b1*c2-b2*c1)
        assert abs(det) == 1
        Bt = sum(abs(r[0]) for r in rows); Ct = sum(abs(r[1]) for r in rows)
        slack = mp.mpf(2)**(-(mp.mp.prec - 40)) * (Bt + Ct + 1)
        Et = sum(abs(r[0]*TH + r[1]*PH + r[2]) for r in rows) + slack
        Y = Bt*TH + Ct*PH + slack
        delta = -mp.log(1 - mp.mpf(2)**(-Et))/mp.log(2) - slack
        f.write(json.dumps({'beta': beta, 'rows': [[str(x) for x in r] for r in rows],
                            'Yceil': str(int(mp.ceil(Y))), 'log2Y': float(mp.log(Y,2)), 'Et_log2': float(mp.log(Et,2)),
                            'delta_num': int(mp.floor(delta*2**20)), 'delta_den': 2**20}) + '\n')
        n += 1
print(f"RESULT c5_cov levels={n} beta_max={betas[-1]} secs={time.time()-t0:.1f}")
