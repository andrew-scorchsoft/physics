"""The Yukawa sign claim: what holds and what doesn't."""
import numpy as np
rng=np.random.default_rng(7); eta=np.diag([-1,1,1,1.])
print("1. Static coupling of each spin part, source T_ab = rho u_a u_b, for any s > 0:")
rho2=1; tr=-1
print("   spin 2: TT - T^2/3 =",round(rho2-tr**2/3,4)," spin 0: T^2/3 =",round(tr**2/3,4)," massless: TT - T^2/2 =",rho2-tr**2/2," ratio massive/massless =",round((2/3)/(1/2),4))
print("2. At s = 0 the positivity test is on a TT + b T^2 with P.T = 0, P lightlike:")
for b in(-.5,-.49,-.51,-1/3,0):
    A=[]; ks=np.array([1,0,0,1.])
    B=[]
    for t in["A","1","2","11","12","22"]:
        T=np.zeros((4,4))
        if t=="A":T=np.outer(ks,ks)
        elif len(t)==1:e=np.eye(4)[int(t)];T=np.outer(ks,e)+np.outer(e,ks)
        else:e,f=np.eye(4)[int(t[0])],np.eye(4)[int(t[1])];T=(np.outer(e,f)+np.outer(f,e))/2
        B.append(T)
    q=lambda S,T:np.trace(S@eta@T.T@eta)+b*np.trace(S@eta)*np.trace(T@eta)
    print("   a=1, b=%+.3f eigenvalues"%b,np.round(np.linalg.eigvalsh([[q(S,T) for T in B] for S in B]),3))
print("3. COUNTEREXAMPLE without equal couplings. Healthy scalar coupled to g1 T1 + g2 T2, g1=-g2=1. Im F_ij = g_i g_j x positive.")
g=np.array([1,-1.]);print("   Im F eigenvalues",np.linalg.eigvalsh(np.outer(g,g)),"(positive, so dark is allowed); force 1-1:",g[0]**2,"attractive; force 1-2:",g[0]*g[1],"REPULSIVE")
print("   macroscopic bodies with fractions (x,1-x):");
for xa,xb in((1,1),(.6,.6),(1,0),(.6,.3)):
    ga=np.array([xa,1-xa])@g;gb=np.array([xb,1-xb])@g;print("    ",xa,xb,"alpha_AB sign and size",round(ga*gb,3))
print("4. Growth bound matters. F(k)=exp(-k^2 L^2)/k^2 has the same Im F as Newton's (P^2=0 only) but is WEAKER at short range:")
from math import erf,exp,pi,sqrt
for x in(.5,1,2,5): 
    G=erf(x/2)-x*exp(-x*x/4)/sqrt(pi); print(f"   r={x}L: force/Newton = {G:.4f};  exp(+s L^2) growth at timelike s breaks the power bound")
print("5. Force from a positive mixture (any subtractions only add delta functions at r=0): r^2 x force is never less than its long-range value and falls with r:")
s=rng.exponential(size=6);w=rng.exponential(size=6);f=lambda r:1+sum(w*(1+s*r)*np.exp(-s*r));print("  ",[round(float(f(r)),4) for r in(.01,.1,.5,1,3,10,40)])
