"""Index and character checks for the parity argument. Exact arithmetic."""
from fractions import Fraction as F
import itertools, numpy as np
print("1. 4-manifolds, flat rank-2 rho: ind(D rho)=2*(-p1/24), ind(D T rho)=2*(4*(-p1/24)+p1)")
for n,p1 in (("K3",-48),("Enriques",-24),("X=K3/(Z2xZ2)",-12)): print("  ",n,2*F(-p1,24),2*(4*F(-p1,24)+p1))
print("   S4, one instanton: spin-1/2: 1; T-twisted:",4*1)
print("   CP2 bundle O(q/2), q=1,3: spin-1/2:",[F(q*q-1,8) for q in(1,3)]," doublet with T:",
      sum(4*(F(q*q,8)-F(1,8))+3 for q in(1,-1)),"-> 3 on the mapping torus (odd): full SU(2)_R differs from Q8 here")
print("2. S3/Q8, equivariant defects 1/(2-chi): Q8 classes chi_rho = -2 (x1), 0 (x6)")
cl=[(-2,1,1),(0,2,1),(0,4,-1)]  # chi_rho, size, a real character
print("   8(2xi_1-xi_rho)   =",sum(n*F(2-c,2-c) for c,n,_ in cl)," (odd -> rho-index of M5 is 1)")
print("   T-twisted version =",sum(n*F((2-c)*2*c,2-c) for c,n,_ in cl)," (even -> gravitino contributes 0)")
print("   8(xi_chi-xi_1)    =",sum(n*F(s-1,2-c) for c,n,s in cl)," (must be even for 8 copies to bound)")
print("   T4/Q8 orbifold check, R=1,rho:",[sum(n*F((2-c)**2*r(c),(2-c))for c,n,_ in cl)/8 for r in(lambda c:1,lambda c:c)],"= [2,-1]")
print("3. Hantzsche-Wendt 5-manifold, R-group 2^{1+4}: signs s in {+-1}^5, det 1")
G=[s for s in itertools.product((1,-1),repeat=5) if np.prod(s)==1]
# spinor(5) x rho_4 : character of S x S* = sum of all even forms' characters
def chi_reg(s): return sum(np.prod([s[i] for i in c]) if c else 1 for k in(0,2,4) for c in itertools.combinations(range(5),k))
inv=sum(chi_reg(s) for s in G)/16; invT=sum(chi_reg(s)*sum(s) for s in G)/16
print("   zero modes: spin-1/2",inv,"; T5-twisted",invT," gravitino (T5+1-2):",invT+inv-2*inv,"-> 5d, 16 supercharges: 1+n_V even, n_V odd")
print("4. 9d on Bott x T2: ind D=1, ind D(T8)=",8*F(-4*-1440,5760)+F(-2*-1440,12),"-> gravitino even; dilatino 1 + n_V even, n_V odd")
p1,p2=2,7; print("   HP2 x T2: ind D=",F(7*p1**2-4*p2,5760),", ind D(T)=",8*F(7*p1**2-4*p2,5760)-F(p1*p1,24)+F(p1*p1-2*p2,12),"(odd! cancelled in string theory only through dH=p1/2)")
print("5. higher supersymmetry, 5d, R doublets rho^k: (gravitini k, spin-1/2 multiplicity)")
def odd_mult(weights): # number of rho copies = (number of odd-spin states)/2
    return sum(1 for w in weights if w%2)//2
for N,k in ((6,3),(8,4)):
    w8=[1,-1]*k; L3=[sum(c) for c in itertools.combinations(w8,3)]
    n=odd_mult(L3) - k   # traceless 3-form
    if N==6: n+=k        # N=6: 14' + 6
    print("   %d supercharges: gravitini %d (even index each), spin-1/2 copies %d -> parity %d"%(4*N,k,n,n%2))
print("6. Calabi-Yau: h11+h21 when an antisymplectic involution exists. Lefschetz: chi(Fix)=16+8*sum chi(O_S)")
def surf(d): # degree d surface in P3
    return d*(d*d-4*d+6), 1+F((d-1)*(d-2)*(d-3),6)
for nm,h,(e,x),pts in (("quintic, x1<->x2",(1,101),surf(5),1),("P11114[8], double cover",(1,149),surf(8),0),
      ("P11112[6], x0->-x0",(1,103),(45,4),3)):  # last: S=P1112[6] has K^2=3, chi=45, chi(O)=4
    print("  ",nm,h,"h11+h21 even:",sum(h)%2==0," chi(Fix)=",e+pts," 16+8chi(O)=",16+8*x)
print("   (3,3) in P2xP2 has (2,83), odd sum: x1<->x2 symmetric members have 9 forced nodes, so no contradiction")
for nm,h in (("Borcea-Voisin (r,a)",None),):
    bad=[(r,a) for r in range(1,21) for a in range(0,12) if ((5+3*r-2*a)+(65-3*r-2*a))%2]; print("   Borcea-Voisin h11+h21=70-4a, odd cases:",len(bad))
