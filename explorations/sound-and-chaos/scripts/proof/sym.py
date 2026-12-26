# Direct check of constraints against Einstein's equations, n=2,3; two scalars, Maxwell flux Q, time dependent.
import sympy as sp
def run(n):
    d=n+1
    t,b,Q=sp.symbols('t b Q',positive=True); xs=sp.symbols('x1:%d'%(n+1))
    N=sp.Function('N')(t,b); B=sp.Function('B')(t,b)
    p1=sp.Function('p1')(t,b); p2=sp.Function('p2')(t,b)
    U,K=sp.symbols('U K')
    co=[t,b,*xs]; D=len(co)
    g=sp.diag(-N**2,B**2,*[b**-2]*n); gi=g.inv()
    G=[[[sum(gi[i,l]*(sp.diff(g[l,j],co[k])+sp.diff(g[l,k],co[j])-sp.diff(g[j,k],co[l])) for l in range(D))/2 for k in range(D)] for j in range(D)] for i in range(D)]
    Ric=sp.zeros(D)
    for j in range(D):
        for k in range(D):
            Ric[j,k]=sp.simplify(sum(sp.diff(G[i][j][k],co[i])-sp.diff(G[i][j][i],co[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(D)) for i in range(D)))
    R=sum(gi[i,i]*Ric[i,i] for i in range(D))
    # Maxwell: sqrt(-g) Z F^{tb}=const=Q  => F_tb = -/+ Q K N B b^n ; F^2=-2 E^2, E=Q K b^n
    E2=(Q*K*b**n)**2; F=sp.zeros(D); F[0,1]=Q*K*N*B*b**n; F[1,0]=-F[0,1]
    dp=[[sp.diff(p,c) for c in co] for p in (p1,p2)]
    kin=sum(gi[i,i]*q[i]**2 for q in dp for i in range(D))
    T=sp.zeros(D)
    for i in range(D):
        for j in range(D):
            T[i,j]=sp.Rational(1,2)*(sum(q[i]*q[j] for q in dp)-g[i,j]*kin/2)-g[i,j]*U/2+(1/(2*K))*(sum(F[i,a]*F[j,a]*gi[a,a] for a in range(D))-g[i,j]*(-2*E2)/4)
    EE=(Ric-g*R/2-T).applyfunc(sp.simplify)
    # Hamiltonian constraint: B^-2=b^2 P, P=r q b^d
    r=sp.Function('r')(t,b); q=sp.Function('q')(t,b)
    u=(b**2)*(sp.diff(p1,b)**2+sp.diff(p2,b)**2)/(2*n); X=U+Q**2*b**(2*n)*K/2
    Pi2=(sp.diff(p1,t)**2+sp.diff(p2,t)**2)/N**2
    P=r*q*b**d
    H=2*EE[0,0]/N**2
    H=H.subs(B,1/(b*sp.sqrt(P))).doit()
    H=H.subs(sp.diff(q,b),q*u/b)
    target=n*sp.diff(r,b)*q*b**(n+2)-X-Pi2/2
    print('n',n,'Ham constraint residual',sp.simplify(H-target))
    M=EE[0,1]; print('  mom constraint G_tb-T_tb =',sp.simplify(M))
    print('  mom residual vs n B_t/(bB)*(-1)... :',sp.simplify(M-(-n*sp.diff(B,t)/(b*B)*0)))
    # static: all components using background equations (2),(3)
    qs,fs,Cs=[sp.Function(s)(b) for s in ('qs','fs','Cs')]; a1,a2=sp.Function('a1')(b),sp.Function('a2')(b)
    us=b**2*(sp.diff(a1,b)**2+sp.diff(a2,b)**2)/(2*n)
    v=qs*fs; sub={N:sp.sqrt(fs)/b,B:1/(b*qs*sp.sqrt(fs)),p1:a1,p2:a2}
    q1=qs*us/b; f1=-Cs*b**n/qs; C1=-Q**2*b**(n-2)*K/qs
    r1=((v/b**d).diff(b)).subs({qs.diff(b):q1,fs.diff(b):f1})
    Us=sp.simplify(n*r1*qs*b**(n+2)-Q**2*b**(2*n)*K/2)
    def red(e):
        e=e.subs(sub).doit()
        q2=sp.diff(q1,b).subs(qs.diff(b),q1); f2=sp.diff(f1,b).subs({Cs.diff(b):C1,qs.diff(b):q1})
        e=e.subs({qs.diff(b,2):q2,fs.diff(b,2):f2}).subs({qs.diff(b):q1,fs.diff(b):f1}).subs(U,Us)
        return sp.simplify(e)
    print('  static residuals',[red(EE[i,i]) for i in range(3)])
for n in (2,3): run(n)
