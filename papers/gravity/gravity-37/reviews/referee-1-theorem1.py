"""Theorem 1 from scratch. Axisymmetric transverse-traceless data with explicit profiles, l = 2 and 3, all four kinds.
Second-order curvature is computed from the metric itself, not from (q0). Then (q0), the edge terms and Q-K are compared."""
import sympy as sp
r,t,R,e=sp.symbols('r theta R epsilon',positive=True)
c1,c2=sp.Rational(2),sp.Rational(-3)
X=[r,t,sp.Symbol('phi')]
bg=sp.diag(1,r**2,r**2*sp.sin(t)**2)
ang=lambda f: sp.integrate(sp.expand(sp.expand_trig(sp.simplify(f*sp.sin(t)))),(t,0,sp.pi))*2*sp.pi
def run(l):
    lam,mu=l*(l+1),(l-1)*(l+2); beta=(R**2-r**2)/(2*R)
    Y0=sp.legendre(l,sp.cos(t)); Y=Y0*sp.sqrt(sp.Rational(2*l+1)/(4*sp.pi)); Yt=sp.diff(Y,t)
    P=r**(l+1)*(c1+c2*r**2); H=lambda f:-sp.diff(f,r,2)+lam*f/r**2
    # odd: X_A = eps_A^B d_B Y -> X_phi = -sin(t) Y_t up to sign
    Xp=sp.sin(t)*Yt; odd=sp.zeros(3); odd[0,2]=odd[2,0]=P/r*Xp
    D=sp.diff(Xp,t)-2*sp.cot(t)*Xp                      # 2 D_(theta X_phi)
    odd[1,2]=odd[2,1]=sp.diff(r*P,r)/mu*D
    # even: h_rr=p/r^3 Y, h_rA=a Y_A, h_AB=-(p/2r) Y q + c (DDY)^TF ; a, c from the two divergence equations
    p=P; a=sp.diff(p/r,r)*r/r/lam*1
    a=(sp.diff(p/r,r)+p/r**2)/lam                       # r^-2(r^2 h_rr)'+h_rr/r - lam a/r^2=0
    c=2/sp.Integer(mu)*(sp.diff(r**2*a,r)-p/(2*r))      # r^-2(r^2 a)'- p/(2r^3) - mu c/(2 r^2)=0
    TF=sp.diff(Y,t,2)+lam*Y/2
    ev=sp.Matrix([[p/r**3*Y,a*Yt,0],[a*Yt,-p/(2*r)*Y+c*TF,0],[0,0,sp.sin(t)**2*(-p/(2*r)*Y-c*TF)]])
    gi=bg.inv()
    def gam0(): return [[[sum(gi[i,m]*(sp.diff(bg[m,j],X[k])+sp.diff(bg[m,k],X[j])-sp.diff(bg[j,k],X[m])) for m in range(3))/2 for k in range(3)] for j in range(3)] for i in range(3)]
    G=gam0()
    def cov(h): return [[[sp.diff(h[i,j],X[k])-sum(G[m][i][k]*h[m,j]+G[m][j][k]*h[i,m] for m in range(3)) for k in range(3)] for j in range(3)] for i in range(3)]
    def sq(h): return sum(gi[i,i]*gi[j,j]*h[i,j]**2 for i in range(3) for j in range(3))
    res={}
    for nm,h in (('odd',odd),('even',ev)):
        C=cov(h); div=[sp.simplify(sum(gi[j,j]*C[i][j][j] for j in range(3))) for i in range(3)]
        tr=sp.simplify(sum(gi[i,i]*h[i,i] for i in range(3)))
        assert div==[0,0,0] and tr==0,(nm,div,tr)
        # R2: second order scalar curvature of bg+e h, using R = g^{jk}(D_i S^i_jk - D_k S^i_ij + SS-SS), S the difference tensor
        hu=gi*h
        g2=gi*h*gi*h*gi     # second order inverse
        g1=-gi*h*gi
        S1=lambda m,j,k: (C[m][j][k]+C[m][k][j]-C[j][k][m])/2      # lowered
        # total-derivative parts are handled by integrating against beta by hand would be error prone, so take full expression:
        Sup1=[[[gi[i,i]*S1(i,j,k) for k in range(3)] for j in range(3)] for i in range(3)]
        Sup2=[[[sum(g1[i,m]*S1(m,j,k) for m in range(3)) for k in range(3)] for j in range(3)] for i in range(3)]
        def DT(S):          # returns function (i,j,k,n)= D_n S^i_jk
            return lambda i,j,k,n: sp.diff(S[i][j][k],X[n])+sum(G[i][m][n]*S[m][j][k]-G[m][j][n]*S[i][m][k]-G[m][k][n]*S[i][j][m] for m in range(3))
        d1,d2=DT(Sup1),DT(Sup2)
        Ric1=sp.Matrix(3,3,lambda j,k:sum(d1(i,j,k,i)-d1(i,i,j,k) for i in range(3)))
        Ric2tr=sum(gi[j,j]*(sum(d2(i,j,j,i)-d2(i,i,j,j) for i in range(3))+sum(Sup1[i][i][m]*Sup1[m][j][j]-Sup1[i][j][m]*Sup1[m][i][j] for i in range(3) for m in range(3))) for j in range(3))
        R2=Ric2tr+sum(g1[j,k]*Ric1[j,k] for j in range(3) for k in range(3))
        bulk=lambda f: sp.integrate(sp.expand(ang(f)*r**2*beta),(r,0,R))
        edge=lambda f: sp.expand(ang(f)*r**2).subs(r,R)
        h2=sq(h); hAB=sum(gi[i,i]*gi[j,j]*h[i,j]**2 for i in (1,2) for j in (1,2)); hnn=h[0,0]; hnA=sum(gi[j,j]*h[0,j]**2 for j in (1,2))
        A2=edge(hnn**2/8-hAB/4); V2=-sp.integrate(sp.expand(ang(h2)*r**2),(r,0,R))/4
        direct=sp.simplify(-bulk(R2)/2-A2+2/R*V2)
        dh2=sum(gi[i,i]*gi[j,j]*gi[k,k]*C[i][j][k]**2 for i in range(3) for j in range(3) for k in range(3))
        q0=sp.simplify(bulk(dh2)/8-edge(hnn**2+2*hnA)/8)
        KK=sp.simplify(bulk(h2)/2)                      # same tensor read as K_ij
        I=lambda f: sp.integrate(sp.expand(f),(r,0,R))
        if nm=='odd':
            K_met=I(beta*(H(P)/2)**2)*lam/sp.Integer(mu)
            K_mom=I(beta*(sp.diff(P,r)**2+lam*P**2/r**2))*lam/sp.Integer(mu)
            exc=I(P**2)*lam/sp.Integer(mu)/R
            print(l,'magnetic metric  : (q0) ok',sp.simplify(direct-q0)==0,'| 4G(Q-K) =',sp.factor(sp.simplify(direct-K_met)))
            print(l,'magnetic momentum: 4G(Q-K) - formula =',sp.simplify(KK-K_mom-exc))
        else:
            J=(sp.diff(P,r)+P/r)/(2*R); J=J.subs(r,R)
            Err=sp.simplify(Ric1[0,0]/Y); F=r**3*Err       # phi^2 -> r^6 E^2/(lam mu) in units 1/(4 pi G)
            K_met=I(beta*(sp.diff(F,r)**2+lam*F**2/r**2))/sp.Integer(lam*mu)
            print(l,'electric metric  : (q0) ok',sp.simplify(direct-q0)==0,'| 4G(Q-K) =',sp.factor(sp.simplify(direct+J**2/(2*mu)-K_met)))
            K_mom=I(beta*H(P)**2)/sp.Integer(lam*mu)
            w=P-P.subs(r,R)*(r/R)**(l+1)
            exc=I(w*H(P))/sp.Integer(lam*mu)/R
            Qm=KK-P.subs(r,R)**2/(2*l*(l-1)*R**2)
            print(l,'electric momentum: 4G(Q-K) - formula =',sp.simplify(Qm-K_mom-exc))
for l in (2,3): run(l)
