import sys, json; sys.path.insert(0,'.')
from fractions import Fraction as F
from atpA import opt
model,an,c,d,out=sys.argv[1],sys.argv[2],F(sys.argv[3]),F(sys.argv[4]),sys.argv[5]
o=opt(an,model,float(c),U=float(1/d))   # LP at input exponent 1/d (d = scale), x in units of d
xs=[str(F(v).limit_denominator(10**6)*d) for v in o[1]]
json.dump({'model':model,'c':str(c),'d':str(d),'eps':'1/1000','annotation':an,'x':xs},open(out,'w')); print('LP opt',o[0])
