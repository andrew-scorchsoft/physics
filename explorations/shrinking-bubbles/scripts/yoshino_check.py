"""Does any vacuum bubble in Yoshino's family (2501.11642 sec. III B) beat A_AH <= 16 pi Dchi E^2?
h = Omega^2 dx^2 + (F/Omega)^2 dchi^2, F=1+a1/r+a2/r^2, Omega=1+M/r+q^2/r^2, F(rB)=0, 2(a2+b2)=a1 b1 (their eq. 17). M=1."""
import numpy as np, sympy as sp
r,a1,a2,b1,b2=sp.symbols('r a1 a2 b1 b2'); F=1+a1/r+a2/r**2; O=1+b1/r+b2/r**2
L=lambda f:sp.diff(r**2*sp.diff(f,r),r)/r**2
print('constraint residual x r^4:',sp.factor(sp.simplify((O*L(F)+F*L(O)-sp.diff(F,r)*sp.diff(O,r))*r**4)))
best=0;neg=0;n=0;wrong=0;eqq=0
for rB in np.linspace(.002,2,400):
  for q in np.linspace(.05,12,400):
    A1=2*(q*q-rB*rB)/(1+2*rB);A2=-rB*rB-A1*rB;E=(1+A1)/2
    # S^2 = r^2 F Omega ; outermost critical point outside rB:  r^3 d(r^2 F O)/dr polynomial
    p=np.polymul([1,A1,A2],[1,1,q*q]) # r^2 F O = p(r)/r^2 -> derivative: r p' - 2p =0
    z=np.roots(np.polysub(np.polymul([1,0],np.polyder(p)),2*p)); z=z[(abs(z.imag)<1e-9)&(z.real>rB)].real
    if len(z)==0: continue
    x=z.max();S2=np.polyval(p,x)/x**2; ratio=S2*4*np.pi/(16*np.pi*E*E); n+=1
    neg+=E<=0
    if ratio>best: best=ratio;arg=(rB,q,E,x)
print('apparent horizons:',n,' with E<=0:',neg,' largest A_AH/(16 pi Dchi E^2):',best,arg)

# Their Fig. 5 (right): where contours cross horizontal lines, read off the plot by pixel colour, against the formulas
read={11.5:(.482,1.211,1.709),9.:(.273,.857,1.268),7.:(.104,None,.911),4.5:(.212,.459,.627)}
lev={11.5:(.2,.4,.6),9.:(.2,.4,.6),7.:(.2,.4,.6),4.5:(.4,.6,.8)}
def cross(q,sg,l):
    last=None
    for rB in np.linspace(.001,2,2000):
        A1=2*(q*q-rB*rB)/(1+2*rB);A2=-rB*rB-A1*rB;E=(1+A1)/2;p=np.polymul([1,A1,A2],[1,1,q*q])
        z=np.roots(np.polysub(np.polymul([1,0],np.polyder(p)),2*p));z=z[(abs(z.imag)<1e-9)&(z.real>rB)].real
        if not len(z): return 'none'
        x=z.max();v=x*x*(1+A1/x+sg*A2/x**2)*(1+1/x+q*q/x**2)/(4*E*E)
        if last is not None and (last-l)*(v-l)<=0: return round(float(rB),3)
        last=v
for q in read:
    for l,m in zip(lev[q],read[q]): print('r_min/M=%.1f level %.1f: plot %s, formulas %s, a2 sign flipped %s'%(q,l,m,cross(q,1,l),cross(q,-1,l)))
