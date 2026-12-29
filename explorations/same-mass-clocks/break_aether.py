"""D259 break: sign of alpha_1 in Einstein-aether theory. Formulas opened: Foster & Jacobson gr-qc/0509083 eq (10),(11);
Jacobson 0801.1547 eqs (4.1)-(4.3) and energy signs after (4.6). gamma=beta=1 (FJ eq 8)."""
import numpy as np, sympy as sp
c1,c2,c3,c4,c14=sp.symbols('c1 c2 c3 c4 c14')
a1=-8*(c3**2+c1*c4)/(2*c1-c1**2+c3**2)
print("alpha1 at c13=0:",sp.simplify(a1.subs(c4,c14-c1).subs(c3,-c1)))
def f(c1,c2,c3,c4):
    c13=c1+c3; c14=c1+c4; c123=c1+c2+c3; D=2*c1-c1**2+c3**2
    al1=-8*(c3**2+c1*c4)/D
    s2=1/(1-c13); s1=D/(2*c14*(1-c13)); s0=c123*(2-c14)/(c14*(1-c13)*(2+c13+3*c2))
    ok=(D/(1-c13)>0)&(c14*(2-c14)>0)&(s2>=1)&(s1>=1)&(s0>=1)
    return al1,ok,(s2,s1,s0)
a,ok,s=f(.1,.1,0.,-.09); print("example c=(0.1,0.1,0,-0.09): alpha1=%.4f healthy=%s speeds^2=%s"%(a,ok,np.round(s,3)))
r=np.random.default_rng(259); C=r.uniform(-1,1,(4,2000000)); a,ok,_=f(*C)
print("random scan: healthy",ok.sum()," with alpha1>0:",(a[ok]>0).sum()," max alpha1 %.3f"%a[ok].max(), " 4*gamma+4+alpha1 min %.3f"%(8+a[ok].min()))
C[2]=-C[0]; a,ok,_=f(*C); print("c13=0 scan: healthy",ok.sum()," max alpha1 %.2e"%a[ok].max())
