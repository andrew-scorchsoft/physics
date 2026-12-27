"""Exact algebra for the sharp charge interval at arbitrary t > 0.

Start from the G16 longitudinal form after dividing by g. This checks
identities, not the reduction to physical modes, limit estimates, endpoint
conditions, shooting charts or approximation argument.
"""
from sympy import symbols, cancel, diff, integrate, fraction, series

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def same(a, b=0):
    q = cancel(a-b)
    assert not q, q


def longitudinal():
    # Begin with exact G16 Q_o. Primitive aY²+psi F_g+H Z².
    r,A,C,u,n,a,E,Pd,ad,H,Hd,psi,psid = symbols(
        'r A C u n a E Pd ad H Hd psi psid')
    Y,Z,M,X,J,U = symbols('Y Z M X J U')
    D=C/(1-r)
    w=r*D
    B=r*M-A*Z/(2*D)
    beta=r/(2-r)
    W=4*r/((1-r)*(2-r)**2)
    dY,dM,dZ=X-B+r*u*Y,U+B-r*u*Y,J-2*B+2*r*u*Y
    dr=r*(1-r)*(A/C-1-u)
    q=(4*n*u*X**2+n*A/w*J**2+4*n*U**2+4*D*B**2+8*u*C*Y*B
       +(4*u*w-4*u**2*C*r-Pd)*Y**2+2*E*Y*Z+A*Z**2)
    def dot(f):
        return sum(diff(f,y)*dy for y,dy in
                   [(r,dr),(C,-A),(Y,dY),(Z,dZ),(M,dM),(a,ad),
                    (psi,psid),(H,Hd)])
    Fg=-2*C*beta*M**2
    f=a*Y**2+psi*Fg+H*Z**2
    squares=(4*n*u*(X+a*Y/(4*n*u))**2+
             4*n*(U-psi*C*beta*M/(2*n))**2+
             n*A/w*(J+w*H*Z/(n*A))**2)
    ba=-Pd+ad-a**2/(4*n*u)
    yy=ba+4*u*w-4*u**2*C*r+2*a*r*u
    zz=A+A**2/D+Hd+2*H*A/D-w*H**2/(n*A)
    mm=(psi*(C*W+2*A*beta**2+2*C*diff(beta,r)*r*(1-r)*u)
        +(1-psi)*4*D*r**2-2*C*psid*beta-psi**2*C**2*beta**2/n)
    my=r*(8*u*C-2*a+4*psi*C*beta*u)
    mz=-2*(A*(2*r-psi*beta*(1-r))+2*H*r)
    yz=2*E-(4*u*C-a)*A/D+4*H*r*u
    mixed=(yy*Y**2+zz*Z**2+mm*M**2+my*M*Y+mz*M*Z+yz*Y*Z)
    same(q+dot(f),squares+mixed)
    same(yz-(2*E-(4*u*C-a)*A/C),
         r*((4*u*C-a)*A/C+4*H*u))
    same(mz,-2*(A*((1-psi)*2*r+psi*(r+beta))+2*H*r))
    same(beta**2/W,r*(1-r)/4)
    same(4*r**2/(1-r)-4*beta*r+2*diff(beta,r)*r*(1-r),W)
    high=(4*n*u*(X+a*Y/(4*n*u))**2+n*A/w*J**2+4*n*U**2
          +4*D*(B+(4*u*C-a)*Y/(4*D))**2
          +(ba-(4*u*C-a)**2/(4*C)+r*a**2/(4*C)+4*u*w-2*E**2/A)*Y**2
          +A/2*((Z+2*E/A*Y)**2+Z**2))
    same(q+dot(a*Y**2),high)
    print("Exact G16 low and high completions, electric correction and gravity factor OK.")


def target_scalar():
    # p here only denotes the additive profile, not the field derivative.
    k,G,S,A,C,n,c,t,L,cL,p,dp=symbols('k G S A C n c t L cL p dp')
    u=k*G**2
    I=n*(G-1)
    dn=-(3-u)*n-C
    dG=(-(2+S)*A/8-dn*(G-1))/n
    def dot(f):
        return sum(diff(f,v)*dv for v,dv in [
            (G,dG),(n,dn),(A,(1-k*G*(G+S))*A),(C,-A),
            (S,-L*k*G*cL),(p,dp)])
    P=2*((1+u)*C+A)
    a0=4*n*G*dG
    v=8*I*G+p
    a=k*a0+k**2*G**2*v
    Ba=-dot(P)+dot(a)-a**2/(4*n*u)
    same(Ba,k**2*G**2*(A*(S*(2+S)+L*cL)/2+dp-k*v**2/(4*n)))
    Bc=C-(3+u)*I+(2+S)*A/8
    same(4*u*C-a,4*k*G*Bc-k**2*G**2*p)
    eps=symbols('eps')
    # incoming overlap as x shrinks; set y=1/n, G=1+cy/6.
    y=symbols('y')
    entry=a.subs({G:1+c*y/6,n:1/y,A:0,C:c,p:-2*c/3+eps})
    same(cancel(entry).subs(y,0),2*k*c+k**2*eps)
    print("Scalar derivative deformation and overlap value OK.")


def limiting_profile():
    t,x,L,eps=symbols('t x L eps',positive=True)
    c=1+t
    C=c-t*x
    A=t*x
    I=c*(1-x)/6
    S=4*c/(3*t)-2
    B=C-3*I+(2+S)*A/8
    ell=(2+t)/2
    b=c*(4+t)/(3*t)
    H=t**2*x*(1-x)/2
    same(B,c/2+(2-t)*x/3)
    same(S+2*B/C,b/C)
    same(1+A/C+x*diff(H,x)/A+2*H/C,ell)
    same(H.subs(x,0))
    same(H.subs(x,1))
    same((2+S)*t/8,c/6)
    M=2*c*(4+t)/(9*t)+t*L/2
    same(M,2*c/3+t*(S*(2+S)+L)/2)
    Lstar=8*c*(4+t)/(9*t**2*(2+t))
    Mstar=M.subs(L,Lstar)
    d=t-(4+t)**2/(9*M)
    same(d.subs(L,Lstar),t**2/(2*c))
    same((d+(1-t)/2)*d-(t/2-d)**2,c*d/2-t**2/4)
    same(Mstar,integrate(t*b**2/(ell*C**2),(x,0,1)))
    same(integrate(t*c/C**3,(x,0,1)),ell*t/c)
    same(integrate(t*b/C**2,(x,0,1)),(4+t)/3)
    same(integrate(t*b/C**2,(x,0,1))**2/integrate(t*c/C**3,(x,0,1)),Mstar)
    Rstar=(S*(2+S)+Lstar)/2
    p=b**2/ell*(1/C-1)+(t*Rstar+eps)*(1-x)
    same(diff(p,x),t*(b**2/(ell*C**2)-Rstar)-eps)
    same(p.subs(x,1))
    same(p.subs(x,0),-2*c/3+eps)
    same((S*(2+S)+L)/2+diff(p,x)/t-b**2/(ell*C**2),
          (L-Lstar)/2-eps/t)
    Y,Z=symbols('Y Z')
    same((b**2/(ell*C**2))*Y**2+ell*Z**2-2*b/C*Y*Z,
         ell*(Z-b/(ell*C)*Y)**2)
    n=((4+t)/12-c*x**3/3+t*x**4/4)/x**3
    G=cancel(1+I/n)
    same(G.subs(x,1),1+c/6)
    same(2*G.subs(x,1)-1,(4+t)/3)
    def dot(f):
        return x*diff(f,x)
    weight=dot(G**-2)+dot(dot(G**-2))
    err=cancel((weight+c/(4+t)*(48*x**3-80*x**4))/x**5)
    assert fraction(err)[1].subs(x,0) != 0
    print("General t centring, static map, electric loss, limiting trial, scalar reserve, Hessian and fifth direction OK.")


def strict_upper():
    t,Ah,uh=symbols('t Ah uh')
    E=2*(t-Ah-uh)
    F1=E/2+uh
    same(F1,t-Ah)
    same(F1**2/E-2*uh,(t-Ah-2*uh)**2/E)
    print("Strict upper bound from a constant trial OK for E>0.")


def limiting_trial():
    u,A,C,r,n,c,z,y,du,dA,dy = symbols('u A C r n c z y du dA dy')
    def dot(f):
        return diff(f,u)*du + diff(f,C)*(-A) + diff(f,A)*dA + diff(f,y)*dy
    P = 2*(C*(1+u)+A)
    D=C/(1-r)
    Z=z/C
    M=(z/c-Z)/2
    Y=y+Z/2
    B=r*M-A*Z/(2*D)
    X=dot(Y)+B-r*u*Y
    U=dot(M)-B+r*u*Y
    J=dot(Z)+2*B-2*r*u*Y
    same(X,dy+J/2)
    same(U,-J/2)
    same(J,r*(z*(A/C**2+1/c-1/C)-2*u*Y))
    Q=(4*n*u*X**2+4*n*U**2+n*A/(r*D)*J**2
        +4*D*B**2+8*u*C*Y*B+(4*u*r*D-4*u**2*C*r-dot(P))*Y**2
        +2*(dA+(u-1)*A)*Y*Z+A*Z**2)
    Q0=cancel(Q).subs(r,0)
    result=(4*n*u*dy**2-dot(P)*y**2-2*z*du*y
          +z**2/2*dot((1-u)/C+A/C**2))
    same(Q0,result)
    # Exact correction on an arbitrary fixed exterior.
    w = r*D
    L = dot(Z)+2*M-2*u*Y
    correction = 4*w*(M**2+u*Y**2)+4*n*u*r*dy*L+(
        n*r**2*(1+u+A/w)-C*r)*L**2
    same(Q,result+correction)
    b,a,a2 = symbols('b a a2')
    Cb=c-a*b+a2*b**2
    Ab=-b*diff(Cb,b)
    same(series((Ab/Cb**2+1/c-1/Cb),b,0,3).removeO(),
         b**2*(a**2/c**3-a2/c**2))
    t,q,AH,uH = symbols('t q AH uH')
    d=t-(2*(1+t)-2*(1+uH+AH)+4*uH)/4-q
    same((1-uH+AH-1/(1+t))/2-q,d-t**2/(2*(1+t)))
    print("Longitudinal constrained limit, boundary cancellation and threshold exactly verified.")


def branch_checks():
    t,x,b,g,Q,a,e,eb,C,R = symbols(
        't x b g Q a e eb C R',positive=True)
    c = 1+t
    # a = -C_b, R = K_phi/K. No division by e or p.
    u, ub = e**2/4, e*eb/2
    ab = a*(e*R-u)/b
    Pb = 2*((1+u)*(-a)+C*ub + a+b*ab)
    Le = a*e-C*eb-2*a*R
    F = (a*e-(C-1)*eb)/2-a*R
    same(e*Le,-Pb)
    same(2*F, Le+eb)
    same(e*F,-Pb/2+ub)
    # General tangent identities. X/(q b^4)=2Nb, X_phi/(q b^4)=(Ne)_b.
    N,Nb,chi,cb,ell,dh,h,dQ,cb2,Xpp=symbols(
        'N Nb chi cb ell dh h dQ cb2 Xpp')
    lb=e*cb/2
    dN=N*(e*chi/2-ell)+g*dh/h-g*(C-1)*dQ/(2*Q)
    dNb=Nb*(e*chi/2-ell)+N*(eb*chi/2+e*cb/2-lb)+g*a*dQ/(2*Q)
    same(2*dNb,(Nb*e+N*eb)*chi-2*Nb*ell+g*a*dQ/Q)
    scalar=(e*dNb+eb*dN+Nb*b*cb+N*(cb+b*cb2)
            -Xpp*chi-g*a*R*dQ/Q+(Nb*e+N*eb)*ell)
    Lchi=(-(N+b*Nb)*cb-b*N*cb2+(Xpp-Nb*e**2/2-N*e*eb)*chi)/g
    same(scalar/g, -Lchi+F*dQ/Q+dh*eb/h)
    # Check the dilation forcing directly.
    same(2*F-eb,Le)
    d, B = symbols('d B')
    same(t-t**2/(2*c), t*(2+t)/(2*c))
    same(B-c*B**2/(t*(2+t)),t*(2+t)/(4*c)-c*(B-t*(2+t)/(2*c))**2/(t*(2+t)))
    heat=d+(1-t)/2
    chiT=Q**2/g*heat/(c*d/2-t**2/4)
    same(2*g*c*chiT-4*Q**2,4*Q**2/(2*c*d-t**2))
    # Check negative as well as positive tuning for fixed t.
    L,eps = symbols('Lambda eps')
    S=4*c/(3*t)-2
    M=2*c*(4+t)/(9*t)+t*L/2
    signed=(-2*c/3+eps)*(1-x)
    same((S*(2+S)+L)/2+diff(signed,x)/t,(M-eps)/t)
    same(M.subs(L,-4*c*(4+t)/(9*t**2)),0)
    print("Charge, moving horizon, scalar tangent, strict bound, diffusion and signed extension OK.")


if __name__=='__main__':
    longitudinal()
    target_scalar()
    limiting_profile()
    strict_upper()
    limiting_trial()
    branch_checks()
