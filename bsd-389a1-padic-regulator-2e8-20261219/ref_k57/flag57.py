import sys, runpy
sys.argv = ['x', '/dev/null']
src = open('ref57.py').read().split('# --- 2.')[0]
g = {}; exec(compile(src, 'ref57_head', 'exec'), g)
ps = [115759081,116750587,128054671,130417003,135243761,138146231,147905353,172406701,192190181,196039871]
res = [(p,) + tuple([g['D_of'](p)[0], g['D_of'](p)[1][4] if g['D_of'](p)[1] else None]) for p in ps]
print('FLAGGED', res)
print('RESULT REF-K57 flagged n=%d admissible=%d Dzero=%d' % (len(ps), sum(r[2] is not None for r in res), sum(r[2] == 0 for r in res)))
