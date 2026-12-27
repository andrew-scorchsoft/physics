from slnc import *
s=sm(1,1,0); F=FAM+s; Fb=neg(F)
V=lor(1,0,F+Fb+Fb+11*s)+lor(0,1,12*s)
print("n",len(V)); N,rows,labels,E=run(V,2,give=True); print("N0",N)
import numpy as np
from flint import fmpz_mat
# find explicit integer solution
keys=sorted(set(E).union(*[set(r) for r in rows])); 
import sympy
M=sympy.Matrix([[r.get(k,0) for k in keys] for r in rows]).T; b=sympy.Matrix([N*E.get(k,0) for k in keys])
sy=sympy.symbols('c0:%d'%len(rows)); print(labels); print(sympy.linsolve((M,b),*sy))
