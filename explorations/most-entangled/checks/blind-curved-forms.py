"""Full quadratic form E2 on five independent radial profiles (master scalar
with leading term T^n rho^(l+1), n=0..4), against -4K. Usage: script Lam l parity"""
import importlib.util,numpy as np,math,sympy as sp,os,sys
q=importlib.util.spec_from_file_location('b',os.path.join(os.path.dirname(os.path.abspath(__file__)),'blind-curved-second-order.py'))
b=importlib.util.module_from_spec(q);q.loader.exec_module(b)
Lam=sp.Rational(sys.argv[1]); l=int(sys.argv[2]); par=sys.argv[3]
D=b.Diamond(float(Lam),N=int(sys.argv[4]) if len(sys.argv)>4 else 20,Nth=14); n=5; M=[b.mode(l,k) for k in range(n)]
W=[b.Wave(l,par,m,Lam) for m in M]
class Sum:                                  # linear superposition without new algebra
    def __init__(s,i,j): s.l,s.par,s.i,s.j=l,par,i,j
    def comps(s,t,r): return [x+y for x,y in zip(W[s.i].comps(t,r),W[s.j].comps(t,r))]
d=[b.E2_wave(D,w) for w in W]; kd=[b.K_can(D,l,m) for m in M]
E=np.diag([x[0] for x in d]); K=np.diag(kd)
for i in range(n):
    for j in range(i):
        E[i,j]=E[j,i]=(b.E2_wave(D,Sum(i,j))[0]-E[i,i]-E[j,j])/2
        K[i,j]=K[j,i]=(b.K_can(D,l,M[i]+M[j])-K[i,i]-K[j,j])/2
g=np.linalg.eigvals(np.linalg.solve(-4*K,E))
print('Lam R^2 = %+.4f f=%.4f l=%d %-4s  max|E2+4K|/max|4K| = %.1e  generalised eigenvalues of E2 vs -4K: %.10f..%.10f  tau source,Hessian %.0e %.0e'
  %(D.Lam*D.R**2,D.f,l,par,np.abs(E+4*K).max()/np.abs(4*K).max(),min(g.real),max(g.real),max(abs(x[2]) for x in d),max(abs(x[3]) for x in d)),flush=True)
if '--show' in sys.argv: np.set_printoptions(precision=8,linewidth=150); print(E); print(-4*K)
