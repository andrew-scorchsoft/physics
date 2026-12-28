"""Q0855. Area deficit at fixed volume, versus vacuum modular Hamiltonian, for gravitational waves in a flat ball.
Units: 4G=1 for both, so  q = -(A - (2/R)V)  at second order, extremised over the shape of the edge,
and  k = 2pi * int beta * T,  beta=(R^2-r^2)/(2R),  T = energy density of the radial scalar that each (l,parity) maps to
(Benedetti-Casini 1908.01800). First-order slice metric h and extrinsic curvature K are transverse-traceless.
All integrals exact, for P(r) = sum c_n r^(l+1+2n).
Checked for l=2 and 3. Each sector prints the matrices of q, k and q-k in the c_n, divided by the angular norm of P_l.
"K data": wave with zero h and extrinsic curvature K_ij.  "h data": the reverse.
Run: python A-graviton-area.py 2 3   (about a minute)"""
import sympy as sp, sys
r,th,e,s=sp.symbols('r theta epsilon sigma'); R=sp.Integer(1); c=sp.symbols('c0:3'); L=lambda x:sp.expand(x)
beta=(R**2-r**2)/(2*R)
def I(f): return sp.integrate(sp.expand(f),(r,0,R))
def run(l):
    lam=l*(l+1); mu=lam-2; x=sp.cos(th); Y=sp.legendre(l,x); Yt=sp.diff(Y,th)
    P=sum(c[n]*r**(l+1+2*n) for n in range(3)); D=lambda f: sp.expand(-sp.diff(f,r,2)+lam*f/r**2)
    ang=lambda f: 2*sp.pi*sp.integrate(sp.expand(sp.simplify(f.subs(th,sp.acos(s)))),(s,-1,1))
    # even TT tensor, components (r,th,ph)
    a=P/r**3; b=sp.diff(P,r)/(lam*r); cc=-a*r**2/2; d=sp.Rational(2,mu)*(r**2*(sp.diff(b,r)+2*b/r)+cc)
    Ytt=sp.diff(Y,th,2); Ypp=sp.sin(th)*sp.cos(th)*Yt
    E=sp.Matrix([[a*Y,b*Yt,0],[b*Yt,cc*Y+d*(Ytt+lam*Y/2),0],[0,0,cc*Y*sp.sin(th)**2+d*(Ypp+lam*Y*sp.sin(th)**2/2)]])
    # odd TT tensor: X_A=(0, sin th dY); r f = F/r^2, F=r P ; g=2F'/(mu r^2)
    F=r*P; f=F/r**3; g=sp.Rational(2,mu)*sp.diff(F,r)/r**2; X=sp.sin(th)*Yt
    Xtp=(sp.diff(X,th)-2*sp.cot(th)*X)/2
    O=sp.Matrix([[0,0,r*f*X],[0,0,r**2*g*Xtp],[r*f*X,r**2*g*Xtp,0]])
    g0=sp.diag(1,r**2,r**2*sp.sin(th)**2); gi=g0.inv(); co=(r,th,sp.Symbol('phi'))
    nY=ang(Y**2)
    def sq(M): N=gi*M; return sp.simplify((N*N).trace())
    out={}
    for name,M in (('odd',O),('even',E)):
        i2=sp.expand(ang(sp.simplify(sq(M)*1))*r**2)      # r^2 * oint K_ij^2
        # ---- K data
        q=sp.Rational(1,2)*I(beta*i2)
        if name=='even': q-= nY*(P.subs(r,R)/R)**2/(2*l*(l-1))
        # ---- h data: second-order scalar curvature
        gg=g0+e*M; gin=(gi-e*gi*M*gi+e**2*gi*M*gi*M*gi)
        G=[[[sum(gin[i,m]*(sp.diff(gg[m,j],co[k])+sp.diff(gg[m,k],co[j])-sp.diff(gg[j,k],co[m])) for m in range(3))/2 for k in range(3)] for j in range(3)] for i in range(3)]
        def trunc(z): z=sp.expand(z); return sum(z.coeff(e,k)*e**k for k in range(3))
        G=[[[trunc(G[i][j][k]) for k in range(3)] for j in range(3)] for i in range(3)]
        R2=0
        for j in range(3):
            for k in range(3):
                if gin[j,k]==0: continue
                z=sum(sp.diff(G[i][j][k],co[i])-sp.diff(G[i][j][i],co[k]) for i in range(3))+sum(G[i][i][m]*G[m][j][k]-G[i][k][m]*G[m][j][i] for i in range(3) for m in range(3))
                R2+=trunc(sp.expand(z)).coeff(e,0)*sp.expand(gin[j,k]).coeff(e,2)+trunc(z).coeff(e,1)*sp.expand(gin[j,k]).coeff(e,1)+trunc(z).coeff(e,2)*sp.expand(gin[j,k]).coeff(e,0)
        R2=sp.expand(ang(sp.simplify(R2)))                     # oint R^(2)[h,h]
        ii=sp.expand(ang(sp.simplify(sq(M))))                    # oint h_ij^2 
        V2=I(-ii*r**2/4)                                       # volume density, traceless h
        MA=M[1:,1:]; ga=gi[1:,1:]; tA=(ga*MA).trace(); tAA=(ga*MA*ga*MA).trace()
        A2=sp.expand(ang(sp.simplify(tA**2/8-tAA/4)))*r**2
        bulk=sp.Rational(1,2)*I(beta*r**2*R2)
        ext=0
        if name=='even':
            # first variation of A-kV under edge shift sig*Y: d/dr of (first-order area density) - k*(first-order vol density) + tilt term
            # A: sqrt(q) with q_AB=h_AB + rho_A rho_B(2nd) + 2 h_rA d_B rho ; linear in h and sig:
            z=sp.diff(r**2*tA/2,r)*Y                                # shift
            tilt=b*Yt*Yt/r**2*r**2                                   # h_{rA} D^A(sig Y)
            J=ang(sp.simplify(z+tilt)).subs(r,R)
            ext=-sp.expand(J)**2/(2*mu*nY)
        qh=-(bulk+A2.subs(r,R)-2/R*V2+ext)
        out[name]=(sp.expand(q),sp.expand(qh),i2)
    # modular Hamiltonian
    DP=D(P); g1=lambda u: sp.diff(u,r)**2+lam*u**2/r**2
    # normalisation of even tensor
    No=nY*sp.Rational(2*lam,mu)
    # even: fix the norm with a test function that vanishes at the edge
    t=r**(l+1)*(1-r**2)**6
    def norm_even(PP):
        a=PP/r**3; b=sp.diff(PP,r)/(lam*r); cc=-a*r**2/2; d=sp.Rational(2,mu)*(r**2*(sp.diff(b,r)+2*b/r)+cc)
        A=sp.expand(a**2+2*lam*b**2/r**2+2*cc**2/r**4+d**2/r**4*sp.Rational(lam*mu,2)); return I(A*r**2)
    Ne=nY*norm_even(t)/I(D(t)**2)
    k={'odd':(No*I(beta*g1(P))/2, No*I(beta*DP**2)/8),'even':(Ne*I(beta*DP**2)/2, Ne*I(beta*g1(DP))/8)}
    return P,DP,No,Ne,nY,out,k
if __name__=="__main__":
    for l in map(int,sys.argv[1:] or ['2']):
        P,DP,No,Ne,nY,out,k=run(l); lam=l*(l+1); mu=lam-2
        print("l",l,"No/nY",No/nY,"Ne/nY",sp.nsimplify(Ne/nY),flush=True)
        for nm in ('odd','even'):
            for i,w in enumerate(('K data','h data')):
                q=out[nm][i]; kk=sp.expand(k[nm][i]); diff=sp.expand((q-kk)/nY)
                H=sp.hessian(sp.expand(q/nY),c); Hk=sp.hessian(sp.expand(kk/nY),c)
                print(nm,w,"\n q",sp.nsimplify(H/2).tolist(),"\n k",sp.nsimplify(Hk/2).tolist(),"\n q-k",sp.nsimplify(sp.hessian(diff,c)/2).tolist())
                import mpmath as mp
                ev=mp.eigsy(mp.matrix((H/2).evalf(30).tolist()),eigvals_only=True); print(" eig q",[mp.nstr(z,5) for z in ev],flush=True)
