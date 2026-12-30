"""Referee check 1. Einstein-aether spin-1 and spin-2 exchange derived from the action,
expanded from scratch (metric signature -+++), then compared with the floor.
S = 1/(16 pi G) int sqrt(-g)[R - K], K = c1 (Du)^2 + c2 (div u)^2 + c3 D_a u^b D_b u^a - c4 a^2 .
"""
import sympy as sp
t,x,y,z,e=sp.symbols('t x y z e'); X=[t,x,y,z]
c1,c2,c3,c4=sp.symbols('c1 c2 c3 c4'); w,k=sp.symbols('omega k',positive=True)
def quad(h,ux):
    """O(e^2) Lagrangian for g=eta+e*h, u_x=e*ux, fields depend on t,z"""
    eta=sp.diag(-1,1,1,1); g=eta+e*h
    T=lambda a:sp.expand(sp.series(sp.expand(a),e,0,3).removeO())
    H=eta*h
    gi=(eta-e*H*eta+e**2*H*H*eta).applyfunc(sp.expand)
    trH=H.trace(); trH2=(H*H).trace()
    sq=1+e*trH/2+e**2*(trH**2/8-trH2/4)
    Gam=[[[T(sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2)
          for c in range(4)] for b in range(4)] for a in range(4)]
    Ric=sp.zeros(4)
    for b in range(4):
        for c in range(4):
            Ric[b,c]=T(sum(sp.diff(Gam[a][b][c],X[a])-sp.diff(Gam[a][b][a],X[c])
              +sum(Gam[a][a][d]*Gam[d][b][c]-Gam[a][c][d]*Gam[d][b][a] for d in range(4)) for a in range(4)))
    R=T(sum(gi[a,b]*Ric[a,b] for a in range(4) for b in range(4)))
    # unit vector: u^x=e*ux free, solve u^t from g u u=-1 to O(e^2)
    a1,a2=sp.symbols('a1 a2'); up=[1+e*a1+e**2*a2,e*ux,0,0]
    n=sp.expand(sum(g[a,b]*up[a]*up[b] for a in range(4) for b in range(4))+1)
    s1=sp.solve(n.coeff(e,1),a1)[0]; s2=sp.solve(n.coeff(e,2).subs(a1,s1),a2)[0]
    up=[sp.expand(q.subs({a1:s1,a2:s2})) if q!=0 else sp.S(0) for q in map(sp.sympify,up)]
    D=sp.Matrix(4,4,lambda a,b:T(sp.diff(up[b],X[a])+sum(Gam[b][a][c]*up[c] for c in range(4)))) # D_a u^b
    # every D is O(e), so contract with eta at O(e^2)
    d=D.applyfunc(lambda q:sp.expand(q).coeff(e,1))
    assert all(sp.expand(q).coeff(e,0)==0 for q in D)
    K=(c1*sum(eta[a,a]*eta[b,b]*d[a,b]**2 for a in range(4) for b in range(4))+c2*d.trace()**2
       +c3*sum(d[a,b]*d[b,a] for a in range(4) for b in range(4))-c4*sum(eta[b,b]*d[0,b]**2 for b in range(4)))
    return sp.expand(T(sq*R).coeff(e,2)-K)
from sympy.calculus.euler import euler_equations
def eom(L,fs):
    return [q.lhs for q in euler_equations(L,fs,[t,z])]
N,V,h=[sp.Function(n)(t,z) for n in('N','V','h')]
pw=sp.exp(sp.I*(k*z-w*t))
def lin(L,fs):
    amp=sp.symbols('A0:%d'%len(fs)); out=[]
    for q in eom(L,fs):
        q=q.subs({f:a*pw for f,a in zip(fs,amp)}).doit(); out.append(sp.expand(sp.simplify(q/pw)))
    return sp.Matrix(out).jacobian(amp)
z4=sp.zeros(4)
c13=c1+c3; c14=c1+c4
# spin 2: h_xx=-h_yy=h. Source term (16piG)*(1/2)h_mn T^mn = (16 pi G) h*sigma
H=z4.copy(); H[1,1]=h; H[2,2]=-h
M2=sp.factor(lin(quad(H,0),[h])[0]); print('spin-2 kernel',M2)
# M2*h+16piG*s=0 with T_xx=-T_yy=s, sigma^2=T_ijT_ij=2s^2 -> exchange S=1/2*h*T*... 
s=sp.symbols('s'); ex2=sp.simplify(-(1/M2)*s**2/(2*s**2))         # coefficient of T_ijT_ij, common factor dropped
# spin 1: h_tx=N, h_xz=0 (gauge), u^x=V. h_mn T^mn/2 = N*T^tx = -N*g_x (T^{tx}=g)
H=z4.copy(); H[0,1]=H[1,0]=N
M1=lin(quad(H,V),[N,V]); ex1=sp.simplify(-M1.inv()[0,0])        # coefficient of g^2
GR=sp.simplify(ex2.subs({c1:0,c2:0,c3:0,c4:0}))
norm=sp.simplify(1/(GR*(k**2-w**2)))                            # GR: F2=1/(1-n^2)
n2=sp.symbols('n2')
F2=sp.factor(sp.simplify((ex2*norm*k**2)).subs(w,sp.sqrt(n2)*k)); F1=sp.factor(sp.simplify(ex1*norm*k**2).subs(w,sp.sqrt(n2)*k))
print('F2/G =',F2); print('F1/G =',F1); print('GR F1 =',sp.simplify(sp.limit(F1.subs({c2:0,c3:0,c4:0}),c1,0)))
# Newton constant from static scalars: h_tt=-2phi, h_ij=-2psi delta
p,q=[sp.Function(n)(z) for n in('p','q')]
H=sp.diag(-2*p,-2*q,-2*q,-2*q); L=quad(H,0)
E=[u.lhs for u in euler_equations(L,[p,q],[z])]; sol=sp.solve([E[0].doit()-sp.Symbol('r'),E[1].doit()],[p.diff(z,2),q.diff(z,2)],dict=True)[0]
gam=sp.simplify(sol[q.diff(z,2)]/sol[p.diff(z,2)]); GN=sp.simplify(sol[p.diff(z,2)]/sol[p.diff(z,2)].subs({c1:0,c4:0}))
print('gamma',gam,' G_N/G',sp.factor(GN))
Z=sp.simplify(sp.limit(-n2*F2,n2,sp.oo)/GN); Zv=sp.simplify(sp.limit(F1,n2,sp.oo)/GN/-2); mu=sp.simplify(F1.subs(n2,0)/GN/-2)
print('Z(spin2)',sp.factor(Z),'| Z(spin1 at n->inf) equal?',sp.simplify(Z-Zv)==0)
al1=-8*(c3**2+c1*c4)/(2*c1-c1**2+c3**2)
print('mu = (1+gamma+alpha1/4)/2 with published alpha1?',sp.simplify(mu-(1+gam+al1/4)/2)==0)
den=sp.expand(sp.denom(sp.together(F1))); cv2=sp.solve(den,n2)[0]; print('c_V^2',sp.factor(cv2))
nu=sp.numer(sp.together(F1)); ww=sp.simplify(-(nu.subs(n2,cv2)/sp.diff(den,n2))/GN); print('w',sp.factor(ww),' identity Z=mu+w/2c^2:',sp.simplify(Z-mu-ww/(2*cv2))==0)
cT2=sp.solve(sp.denom(sp.together(F2)),n2)[0]; print('cT^2',cT2,' P_T/P_E',sp.simplify(Z)/sp.sqrt(cT2)**3, ' (published (1-c14/2)/cT)')
