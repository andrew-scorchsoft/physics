# Symbolic Einstein tensor + reduced action check. Gauge I: ds2=-h dt2+dl2/h+R2 dOm ; Gauge II: ds2=-e^{2a}dt2+ds2+R2 dOm
import sympy as sp
def einstein_check(gtt,grr,R,x,A,phi,q,m):
    t,th,ph=sp.symbols('t theta varphi'); X=[t,x,th,ph]
    g=sp.diag(gtt,grr,R**2,R**2*sp.sin(th)**2); gi=g.inv(); n=4
    G=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    Ric=sp.zeros(4)
    for b in range(n):
        for c in range(n):
            Ric[b,c]=sp.simplify(sum(sp.diff(G[a][b][c],X[a])-sp.diff(G[a][b][a],X[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(n)) for a in range(n)))
    F=sp.zeros(4); F[1,0]=sp.diff(A,x); F[0,1]=-F[1,0]
    F2=sum(F[a,b]*F[a,b]*gi[a,a]*gi[b,b] for a in range(4) for b in range(4))
    D=[-sp.I*q*A*phi, sp.diff(phi,x),0,0]; Dc=[sp.I*q*A*phi, sp.diff(phi,x),0,0]
    E=sp.zeros(4)
    for a in range(4):
        for b in range(4):
            E[a,b]=sp.simplify(Ric[a,b]+3*g[a,b]-2*(sum(F[a,c]*F[b,c]*gi[c,c] for c in range(4))-g[a,b]*F2/4)-2*D[a]*Dc[b]-2*Dc[a]*D[b]-2*m**2*g[a,b]*phi**2)
    # Bianchi-independent matter eqs
    sg=sp.sqrt(-gtt*grr)*R**2
    mx=sp.diff(sg*gi[0,0]*gi[1,1]*F[1,0],x)-2*q**2*A*phi**2*gi[0,0]*sg   # nabla_a F^{ab} = 2 q^2 A^b phi^2
    kg=sp.diff(sg*gi[1,1]*sp.diff(phi,x),x)-q**2*A**2*gi[0,0]*sg*phi-m**2*sg*phi
    return E,mx,kg
x=sp.symbols('x',positive=True); q,m=sp.symbols('q m',positive=True)
R,h,A,p,al=[sp.Function(n)(x) for n in ['R','h','A','phi','alpha']]
d=lambda f,k=1: sp.diff(f,x,k)
# Gauge I
E,mx,kg=einstein_check(-h,1/h,R,x,A,p,q,m)
R2=-2*R*(d(p)**2+q**2*A**2*p**2/h**2)
rep={}
C=(R**2*0+ h*d(R)**2+R*d(R)*d(h)-1 - 3*R**2 + R**2*d(A)**2 +2*m**2*R**2*p**2*sp.Rational(1,1) -2*R**2*h*d(p)**2-2*R**2*q**2*A**2*p**2/h)
hh=6+2*d(A)**2-4*m**2*p**2*sp.Rational(1,2)*1+4*q**2*A**2*p**2/h-2*d(h)*d(R)/R
sol=sp.solve([sp.expand(E[0,0])],[d(h,2)],dict=True)[0][d(h,2)]; print("h''=",sp.simplify(sol))
kk=sp.simplify(E[0,0]/h**2+E[1,1]); print("null comb:",sp.simplify(kk.subs(d(R,2),R2)))
thth=sp.simplify(E[2,2].subs(d(R,2),R2)); print("theta theta:",sp.expand(thth))
print("Maxwell",sp.simplify(mx)); print("KG",sp.expand(kg))
# throat check: R=r0, h=k2 x^2, A=e x
r0=sp.symbols('r0',positive=True); e=sp.sqrt(1+3*r0**2)/r0; k2=(1+6*r0**2)/r0**2
E0,mx0,_=einstein_check(-(k2*x**2),1/(k2*x**2),r0+0*x,x,e*x,sp.Integer(0)*x,q,m); print("throat residual",sp.simplify(E0),sp.simplify(mx0))
# gauge II
E,mx,kg=einstein_check(-sp.exp(2*al),sp.Integer(1),R,x,A,p,q,m)
a2=sp.solve(E[0,0],d(al,2))[0]; print("alpha''=",sp.simplify(a2))
r2=sp.solve(E[2,2],d(R,2))[0]; print("R''=",sp.simplify(r2))
c=sp.simplify(E[1,1].subs(d(al,2),a2).subs(d(R,2),r2)); print("constraint*:",sp.expand(sp.simplify(c*R**2)))
