"""Hostile test of the split inequality, by exact convex optimisation (not random maps).
A map L from {O, psi} to states of species 1 is fixed, for our purposes, by three blocks
P = L(|O><O|), Q = L(|psi><psi|), R = L(|psi><O|).
  quantum mechanics (CP):        [[P, R^+],[R, Q]] >= 0
  can't entangle a qubit (PPT):  [[P, R],[R^+, Q]] >= 0 as well.
We ask the solver for the LARGEST response |Tr(Y R)| given  <n_h> in P <= x  and  <n_g> in Q <= y.
The proof says: with PPT, max^2 <= x (1+y) for Y = a_g a_h. Without PPT nothing stops it."""
import numpy as np, cvxpy as cp
def ann(n): return np.diag(np.sqrt(np.arange(1,n)),1)
def solve(Y,Nh,Ng,x,y,ppt,cp_=True):
    D=len(Y); P=cp.Variable((D,D),symmetric=True);Q=cp.Variable((D,D),symmetric=True);R=cp.Variable((D,D))
    # everything here is real: the problem is unchanged by complex conjugation, so real blocks reach the maximum
    c=[cp.trace(P)==1,cp.trace(Q)==1,cp.trace(R)==0,cp.trace(Nh@P)<=x,cp.trace(Ng@Q)<=y]
    if cp_: c.append(cp.bmat([[P,R.T],[R,Q]])>>0)
    if ppt: c.append(cp.bmat([[P,R],[R.T,Q]])>>0)
    p=cp.Problem(cp.Maximize(cp.trace(Y@R)),c); p.solve(solver="CLARABEL"); return p.value
print("Bose pair Y = a_g a_h. Fock cut-off c per mode. Columns: largest |r|^2 found / bound x(1+y)")
print("  c   x=<n_h>vac  y=<n_g>psi  bound      with PPT   ratio   | quantum mechanics only")
for c in (3,4,5):
    a=ann(c);I=np.eye(c);g=np.kron(a,I);h=np.kron(I,a)
    for x,y in ((.01,.05),(.01,1.),(.1,.3),(.3,1.)):
        if c==5 and x!=.01: continue
        b=x*(1+y); r=solve(g@h,h.T@h,g.T@g,x,y,True)**2; q=solve(g@h,h.T@h,g.T@g,x,y,False)**2
        print(f"{c:3d}  {x:8.2f}  {y:8.2f}   {b:.5f}   {r:.5f}   {r/b:.4f}  | {q:.4f}  ({q/b:.1f} x bound)")
print("\nControl, a dark vacuum: x = 0")
a=ann(3);I=np.eye(3);g=np.kron(a,I);h=np.kron(I,a)
print("  PPT: |r|^2 =",round(solve(g@h,h.T@h,g.T@g,0,1.,True)**2,8),"  QM only:",round(solve(g@h,h.T@h,g.T@g,0,1.,False)**2,6))
print("\nOne-point response Y = a_h (bound is x; psi may be as hot as it likes: y <= 10)")
for c in (6,12):
    a=ann(c);n=a.T@a
    for x in (.01,.1,.5):
        r=solve(a,n,n,x,10.,True)**2; q=solve(a,n,n,x,10.,False)**2; print(f"  c={c:2d} x={x:4.2f}  PPT {r:.5f} ratio {r/x:.4f} | QM only {q:.4f}")
print("\nNumber-type response Y = a_g^+ a_h. Bound n_h(vac) n_g(psi) [PPT] or n_g(vac) n_h(psi) [QM only is enough]")
c=4;a=ann(c);I=np.eye(c);g=np.kron(a,I);h=np.kron(I,a)
for x,y in ((.05,.5),(.2,1.)):
    # QM-only bound: vac occupation of g <= x, psi occupation of h <= y
    q=solve(g.T@h,g.T@g,h.T@h,x,y,False)**2; print(f"  n_g(vac)<={x} n_h(psi)<={y}: QM only {q:.5f}, bound {x*y:.5f}, ratio {q/(x*y):.4f}")
print("\nFermions, exact (no cut-off). Y = c_g c_h, bound x whatever psi holds")
s=ann(2);Z=np.diag([1.,-1]);I=np.eye(2);g=np.kron(s,I);h=np.kron(Z,s)
even=np.diag(np.kron(Z,Z)); 
for x in (.01,.1,.4):
    r=solve(g@h,h.T@h,g.T@g,x,1.,True)**2; q=solve(g@h,h.T@h,g.T@g,x,1.,False)**2
    print(f"  x={x:4.2f}  PPT {r:.5f} ratio {r/x:.4f} | QM only {q:.4f}")
print("\nLeast glow at fixed response r and excess heat d: max(n_g,n_h) in the vacuum, against")
print("mu = [sqrt((1+d)^2+4r^2)-(1+d)]/2.  Here x is raised until the response fits, with <n_g>psi <= x + d.")
def best(x,d,c=4):
    a=ann(c);I=np.eye(c);g=np.kron(a,I);h=np.kron(I,a);D=c*c
    P=cp.Variable((D,D),symmetric=True);Q=cp.Variable((D,D),symmetric=True);R=cp.Variable((D,D))
    con=[cp.trace(P)==1,cp.trace(Q)==1,cp.trace(R)==0,cp.bmat([[P,R.T],[R,Q]])>>0,cp.bmat([[P,R],[R.T,Q]])>>0]
    for n in (g.T@g,h.T@h): con+=[cp.trace(n@P)<=x,cp.trace(n@Q)<=x+d]
    p=cp.Problem(cp.Maximize(cp.trace(g@h@R)),con);p.solve(solver="CLARABEL");return p.value
for r,d in ((.1,0.),(.1,.5),(.3,.2),(.3,1.)):
    lo,hi=0,1.
    for _ in range(14):
        m=(lo+hi)/2
        if best(m,d)>=r: hi=m
        else: lo=m
    mu=(np.sqrt((1+d)**2+4*r*r)-(1+d))/2; print(f"  r={r} d={d}: least {hi:.5f}  mu {mu:.5f}  ratio {hi/mu:.3f}  (cut-off 4: an upper value)")
