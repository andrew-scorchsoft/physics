"""D263 blind solver: screened body with cosmological field phi = t + v.x + psi0(r) (body rest frame).
A. first-order l=1 exterior solution, its uniqueness (power-law exponents), exact shift property.
B. order v shift vector g_0i -> alpha_1.   C. numerical l=1 solution through a smooth star."""
import sympy as sp, numpy as np
r,z=sp.symbols('r z',positive=True)       # z=cos(theta)
a,b,G,s,C=sp.symbols('alpha_H beta_1 GM s C'); b3=-4*b*(1+a)-2*b**2
# general axisymmetric operators for F(r,z)
def lap(F): return sp.diff(r**2*sp.diff(F,r),r)/r**2+sp.diff((1-z**2)*sp.diff(F,z),z)/r**2
def dot(F,H): return sp.diff(F,r)*sp.diff(H,r)+(1-z**2)*sp.diff(F,z)*sp.diff(H,z)/r**2
def hess(F,H): # F_ij H_ij = (lap(F.H) - F.lapH - H.lapF)/2 with gradients
    return (lap(dot(F,H))-dot(F,lap(H))-dot(H,lap(F)))/2
def eqs(Phi,psi):
    chi=Phi+dot(psi,psi)/2; Psi=Phi+a*chi; L=lap(psi)
    P=a*(4*lap(Psi)-2*(L**2-hess(psi,psi)))-4*b*(L**2+dot(L,psi))-2*b3*lap(chi)
    e1=4*lap(Psi)+P
    e2=dot(P,psi)+P*L+4*a*(lap(chi)*L-hess(chi,psi))-4*b*(lap(dot(psi,chi))-dot(L,chi)-L*lap(chi))
    return e1,e2,P,chi
v,eps=sp.symbols('v epsilon')
psi0=2*sp.sqrt(2*G*r); K=(a+b)/(1+a+b)
if __name__=='__main__':
    psi=psi0+v*r*z                         # all orders in v
    Phi=-G/r-K*(dot(psi,psi)-dot(psi0,psi0))/2
    print('A. exterior residuals, exact in v:',[sp.simplify(q) for q in eqs(Phi,psi)[:2]])
    d=r**s*z; ch=C*r**(s-sp.Rational(3,2))*z
    psi=psi0+eps*d; Phi=-G/r+eps*(ch-dot(psi0,d))
    e=[sp.simplify(sp.diff(q,eps).subs(eps,0)/z/r**(s-sp.Rational(7,2))) for q in eqs(Phi,psi)[:1]]
    e2=sp.simplify(sp.diff(eqs(Phi,psi)[1],eps).subs(eps,0)/z/r**(s-5))
    Cs=sp.solve(sp.simplify(e[0]),C)
    print('   l=1 exponent condition:',sp.factor(sp.simplify(e2.subs(C,Cs[0]))))
    # B
    psi=psi0+eps*r*z; Phi=-G/r-eps*K*dot(psi0,r*z)
    _,_,P,chi=eqs(Phi,psi); A3=4*b+2*a     # in units of f
    # covariant dL/dX-type source: P_hat = P + 2 alpha_H lap chi (R contains -2 lap Phi explicitly)
    P1=sp.diff(P+2*a*lap(chi),eps).subs(eps,0); c1=sp.diff(chi,eps).subs(eps,0)
    # S_i = P psi_i + A3( lap psi d_i chi - d_i(psi.chi) ), first order in v
    Sr=P1*sp.diff(psi0,r)+A3*(lap(psi0)*sp.diff(c1,r)-sp.diff(dot(psi0,c1),r))
    St=A3*(lap(psi0)*sp.diff(c1,z)/r-sp.diff(dot(psi0,c1),z)/r)   # times -sin(theta): v_i part = St
    al=sp.simplify(St*r**3); be=sp.simplify(Sr/z*r**3)
    print('B. S_i = (al v_i + (be-al) n_i n.v)/r^3, al,be =',sp.factor(al),sp.factor(be),' conserved: be=-2al',sp.simplify(be+2*al)==0)
    X=sp.symbols('x y w',real=True); R=sp.sqrt(sum(q**2 for q in X)); V=(0,0,1)
    N=[al/2*(V[i]/R+X[i]*X[2]/R**3) for i in range(3)]
    S=[al*(V[i]-3*X[i]*X[2]/R**2)/R**3 for i in range(3)]
    print('   Coulomb gauge div N, lap N - S :',sp.simplify(sum(sp.diff(N[i],X[i]) for i in range(3))),
          [sp.simplify(sum(sp.diff(N[i],q,2) for q in X)-S[i]) for i in range(3)])
    # charge: flux of N gradient must equal surface moment of S: checked by l=0 part
    Q=sp.simplify(sp.integrate(be*z**2,(z,-1,1))*2*sp.pi); l0=sp.simplify(al/2*(1+sp.Rational(1,3)))
    print('   l=0 amplitude of N_z =',l0,'; -Q/(4 pi) =',sp.simplify(-Q/(4*sp.pi)))
    al1=sp.factor(sp.simplify(-2*al/G)); print('   N ~ al v_i/r up to a gradient => alpha_1 =',al1)
    mu=1-a-3*b
    print('   alpha_1/8-(mu-1) =',sp.factor(sp.simplify(al1/8-(mu-1))))
    # C numerics. Horndeski-frame potential y = Phi1+(aH+b1) chi1 makes the l=1 system second order in (y,d)
    from scipy.integrate import solve_ivp
    pf,ff,d,y=[sp.Function(n)(r) for n in ('p','F','d','y')]
    Sg,Fr=sp.symbols('S0 F1'); 
    c=(y+pf.diff(r)*d.diff(r))/(1+a+b)
    psi=pf+eps*d*z; Phi=ff+eps*(y-(a+b)*c)*z
    e1,e2,_,_=eqs(Phi,psi); Q=e2-K*(dot(e1,psi)+e1*lap(psi))
    lin=lambda q: sp.expand(sp.simplify(sp.diff(q,eps).subs(eps,0)/z))
    E1,Q1=lin(e1),lin(Q)
    top=max([k.derivative_count for k in (E1.atoms(sp.Derivative)|Q1.atoms(sp.Derivative)) if k.expr in (d,y)])
    print('C. highest derivative of (y,delta) in the l=1 system:',top)
    m=r**3/(1+r**2)**sp.Rational(3,2); sig=4*sp.diff(m,r)/r**2
    Q1=Q1+K*(sp.diff(sig,r)*sp.diff(d,r)+sig*lap(d*z)/z)
    ks=[sp.Symbol('k%d'%i) for i in range(6)]
    rep={sp.Derivative(d,(r,2)):ks[0],sp.Derivative(y,(r,2)):ks[1],sp.Derivative(d,r):ks[2],sp.Derivative(y,r):ks[3],d:ks[4],y:ks[5]}
    def run(av,bv,rmax=1e4):
        gn=1/(1-av-3*bv); k=(av+bv)/(av+2*bv)
        ZZ=2*gn*m/r+gn*k*(1+av+bv)*sp.diff(m,r); S0=sp.sqrt(ZZ)
        F1=gn*(m/r**2-k*(av+bv)/2*sp.diff(m,r,2))
        ps=[sp.Symbol('P%d'%j) for j in range(1,8)]; fs=[sp.Symbol('G%d'%j) for j in range(1,8)]
        def red(q):
            q=q.subs({a:av,b:bv})
            for j in range(7,1,-1): q=q.subs({sp.Derivative(pf,(r,j)):ps[j-1],sp.Derivative(ff,(r,j)):fs[j-1]})
            q=q.subs({sp.Derivative(pf,r):ps[0],sp.Derivative(ff,r):fs[0]})
            return sp.expand(q.subs(rep))
        co=[[red(q).coeff(kk) for kk in ks] for q in (E1,Q1)]
        used=sorted({x for row in co for q in row for x in sp.sympify(q).free_symbols if x!=r},key=str)
        bg=[sp.diff(S0,r,int(str(x)[1:])-1) if str(x)[0]=='P' else sp.diff(F1,r,int(str(x)[1:])-1) for x in used]
        gb=sp.lambdify(r,bg,'numpy',cse=True); gc=sp.lambdify([r]+used,co,'numpy',cse=True)
        def rhs(lr,Y):
            R=np.exp(lr); M=np.array(gc(R,*gb(R)),float)
            kn=np.array([Y[1]/R,Y[3]/R,Y[0],Y[2]])          # d',y',d,y ; Y1=r d', Y3=r y'
            dd=-np.linalg.solve(M[:,:2],M[:,2:]@kn)
            return [Y[1],R*R*dd[0]+Y[1],Y[3],R*R*dd[1]+Y[3]]
        # (y=r, delta=0) is an exact second regular solution (uniform acceleration), so only one run is needed
        r0=.02; ev=np.log([1.,2.,5.,20,60,150,300])
        q=solve_ivp(rhs,(np.log(r0),ev[-1]),[r0,r0,0,0],t_eval=ev,rtol=1e-7,atol=1e-9,method='LSODA')
        Y=q.y.copy(); al=-Y[2,-1]/np.exp(ev[-1]); Y[2]+=al*np.exp(ev); Y[3]+=al*np.exp(ev)
        Rr=np.exp(ev); g=Y[0]/Rr
        sf=sp.lambdify(r,S0,'numpy'); Sn=np.array([float(sf(q)) for q in Rr])
        chi1=(Y[2]+Sn*Y[1]/Rr)/(1+av+bv); ph1=Y[2]-(av+bv)*chi1
        print('  aH,b1=',av,bv,' -K=%.4f'%(-(av+bv)/(1+av+bv)))
        print('    r           ',np.round(Rr,1)); print('    delta/(v r) ',np.round(g/g[-1],4))
        print('    log slope d(delta/r)/dln r over its value at r=300:',round((g[-1]-g[-2])/np.log(2)/g[-1],4))
        print('    Phi1/(psi0 prime * local v)',np.round(ph1/Sn/g,4))
    for av,bv in((.1,.05),(.01,.005),(-.04,.05),(-.049,.05),(-.05,.05)): run(av,bv)
