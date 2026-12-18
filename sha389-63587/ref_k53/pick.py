import random, cypari2
gp = cypari2.Pari(); E = gp('ellinit([0,1,1,-2,0])')
ps = [int(p) for p in gp('primes([54582, 63559])')]
anom = [p for p in ps if int(gp.ellap(E, p)) == 1]; ss = [p for p in ps if int(gp.ellap(E, p)) == 0]
random.seed(20261218); smp = sorted(random.sample([p for p in ps if p != 54583], 9))
extra = anom[:1]
L = [54583] + smp + extra + [63577, 63587]
print("ANOMALOUS in range", anom, "SUPERSINGULAR in range", ss)
print("SAMPLE", L)
open('sample.txt', 'w').write('\n'.join(map(str, L)) + '\n')
