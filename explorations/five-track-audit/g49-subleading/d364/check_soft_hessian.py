#!/usr/bin/env python3
"""D364 independent canonical scalar Hessian and Fourier-weight audit."""
import sympy as s
x,y=s.symbols('x y',real=True,positive=True); I=s.I
cb,d,n=s.symbols('c d n',real=True); j=cb*(x+I*y)+d; jb=cb*(x-I*y)+d
# B_n modular transform factor after differentiating jbar^n and adding connection.
assert s.simplify(-I*y*n*cb/jb+n*j/(2*jb)-n/2)==0
b,T,B=s.symbols('b T B'); Phi=(T-B)/(I*s.sqrt(2)); A=(T+B)/s.sqrt(2)
# hyperbolic metric normal coords φ=Φ+bA²/2, a=A−bΦA
Dy=-b*Phi+b*b*(Phi*Phi-A*A)/2
Dx=b*A-b*b*Phi*A
assert s.expand(Dx-I*Dy)==s.sqrt(2)*b*T+I*b*b*T*T
assert s.expand(Dx+I*Dy)==s.sqrt(2)*b*B-I*b*b*B*B
# On generic f, T² coefficient at fixed canonical Einstein metric.
f=s.Function('f')(x,y)
dbar=lambda f:(s.diff(f,x)+I*s.diff(f,y))/2
Bop=lambda f,n:-I*y*dbar(f)+s.Rational(1,2)*n*f
assert s.simplify(Bop(Bop(f,0),1)+y*y*dbar(dbar(f))+I*y*dbar(f))==0
# Explicit Taylor f(x+yDx,y+yDy): terms through quadratic.
lin=y*(Dx*s.diff(f,x)+Dy*s.diff(f,y)); quad=y*y/2*(Dx*Dx*s.diff(f,x,2)+2*Dx*Dy*s.diff(f,x,y)+Dy*Dy*s.diff(f,y,2))
T2=s.expand(lin+quad).coeff(T,2).subs(B,0)
assert s.simplify(T2+b*b*Bop(Bop(f,0),1))==0
print('modular weight sign, normal scalar expansion, second Taylor coefficient pass')
# General log-polynomial weight action.
r,m,L=s.symbols('r m L'); P=s.Function('P')(L)
Dr=lambda p:s.diff(p,L)-r*p
expr=s.expand((Dr(Dr(P))+Dr(P))/4)
assert s.simplify(expr-(s.diff(P,L,2)+(1-2*r)*s.diff(P,L)+r*(r-1)*P)/4)==0
q=s.exp(2*s.pi*I*x-2*s.pi*y)
for r0 in [0,s.Rational(1,2),1,2]:
    for m0 in range(4):
        f0=q*y**(-r0)*s.log(y)**m0
        expected=q*y**(-r0)*expr.subs(r,r0).subs(P,L**m0).doit().subs(L,s.log(y))
        assert s.simplify(Bop(Bop(f0,0),1)-expected)==0
print('16 Fourier r/log actions exact; r=1/2 coefficient −1/16, r=0 or 1 constant vanishes')
print('examples: r=0 log y -> 1/4; r=1 log y -> −1/(4y), r=1/2 log y -> −log y/(16√y)')
