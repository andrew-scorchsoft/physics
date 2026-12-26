import sympy as sp
v,y,z,X,k,k0,t,C,J=sp.symbols('v y z X k k0 t C J')
w=y+z;E=1/(1-2*v);g=(v+y)*E
f=lambda k:sp.Matrix([z-v,2*y-w*g,2*z-k*w*g,-(g**2+(4*v+2*y)*E)+X*(3-g-w*E)+k*X*(g-X)])
S=sp.Matrix([v,y,z,X]); d=sp.Matrix([0,0,-w*g,X*(g-X)])
print('split',sp.simplify(f(k)-f(k0)-(k-k0)*d).T)
Jf=X*w/(g-X); gr=lambda F:sp.Matrix([F]).jacobian(S)
print('J along d',sp.simplify((gr(Jf)*d)[0]))
Jd=sp.together((gr(Jf)*f(k))[0].subs(X,g*J/(w+J))); Jd=sp.simplify(Jd); print('dJdx has k:',Jd.has(k)); print(sp.collect(sp.expand(sp.simplify(Jd*(1))),J) if False else sp.factor(Jd))
print("X=g:",sp.simplify(((f(k)[3]-(gr(g)*f(k))[0]).subs(X,g))-(-w*E*(1+2*g))))
# terminal expansion: P_F(t)=-d.grad(F_T) at the state a backward time t from the surface: compute F_T(state+eps d) by series
zt=sp.symbols('z_t',positive=True); n=3
V=sp.Matrix([v,y,z,J]); XJ=g*J/(w+J); fJ=sp.Matrix([z-v,2*y-w*g,2*z-k0*w*g,Jd]); dJ=sp.Matrix([0,0,-w*g,0])
# backward state series
L=lambda F:(sp.Matrix([F]).jacobian(V)*fJ)[0]
sub={v:C,y:0,z:zt,J:J}
st=[C,0,zt,J]; ser=[]
for i in range(4):
    F=V[i];s=0;fac=1
    for m in range(3): s+=(-t)**m/sp.factorial(m)*F.subs(sub); F=L(F) if m<2 else F
    ser.append(sp.expand(s))
# terminal functional gradient by adjoint: lam(t) row, dlam/dt = lam*Df (backward time)
A=fJ.jacobian(V)
def P(F0): # gradient at surface of terminal functional: F_T = F - (F'/y') y at y=0
    a=sp.Matrix([[sp.diff(F0,q) for q in V]]); lam=a.copy(); Fd=(a*fJ)[0]; lam[1]=lam[1]-Fd/fJ[1]
    lam=lam.subs(sub); l0=lam; A0=A.subs(sub); l1=l0*A0
    Ad=sp.Matrix(4,4,lambda i,j:L(A[i,j])).subs(sub); l2=(l1*A0+l0*(-Ad))
    lt=l0+t*l1+t**2/2*l2
    dv=sp.Matrix(4,1,lambda i,j:sum((-t)**m/sp.factorial(m)*q.subs(sub) for m,q in enumerate([dJ[i],L(dJ[i]),L(L(dJ[i]))])))
    p=sp.expand(-(lt*dv)[0]); return [sp.factor(sp.simplify(p.coeff(t,m))) for m in range(3)]
pj=P(J); pc=P(v); print('P_J',pj[:2],'t2 at J=0:',sp.factor(pj[2].subs(J,0))); print('P_C',pc[:2])
