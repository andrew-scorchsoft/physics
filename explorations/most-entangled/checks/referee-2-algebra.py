"""Slice algebra of section 3, symbolic in l and (where stated) in n = D-2.  Written from the constraint, not from referee-1's script.
Starting point, derived by hand in referee-2.md, for any transverse traceless data and any D:
  Q0 = 1/2 int beta K_ij K_ij + 1/8 int beta (d_k h_ij)^2 - 1/8 oint (h_nn^2 + 2 h_nA^2)
and Q = Q0 - (value at the stationary edge).  A form f(P,P',..) is a total derivative iff its Euler operator vanishes.
Run: python referee-2-algebra.py   (D = 4, and vector and tensor for symbolic n; about two minutes).  Scalar modes in any D: referee-2-scalar.py"""
import sympy as sp
r,l,n,R=sp.symbols('r l n R',positive=True); p=sp.symbols('p0:9')
def d(f): return sp.diff(f,r)+sum(sp.diff(f,p[i])*p[i+1] for i in range(8))
def primitive(f):
    """f quadratic in p_i: return (bulk remainder c(r) p_i^2, B) with f = remainder + B'"""
    f=sp.expand(f); B=0
    for hi in range(8,0,-1):
        for lo in range(hi-1,-1,-1):
            c=sp.together(f.coeff(p[hi],1).coeff(p[lo],1))
            if c==0: continue
            b=c*p[lo]**2/2 if lo==hi-1 else c*p[hi-1]*p[lo]
            B+=b; f=sp.expand(sp.expand(f)-sp.expand(d(b)))
    return sp.factor(sp.simplify(f)),sp.sympify(B)
beta=(R**2-r**2)/(2*R); z=lambda e:sp.factor(sp.simplify(sp.expand(e)))
def run(kind,n):
    L=l+(n-2)/2; LL=sp.expand(L*(L+1)); la=l*(l+n-1); m=(l-1)*(l+n)
    D=lambda f:-d(d(f))+LL*f/r**2
    # orthonormal squares r^n oint, divided by the mode's norm Y (scalar, vector or tensor harmonic, normalised to one)
    if kind=='V':
        f=lambda x:(0,r**(-n/2-1)*x*1, 2*r**(-n)*d(r**(n/2)*x)/m)                  # K_rA/r, K_AB/r^2 in units of X, D(X)
        ip=lambda a,b:(0,2*r**n*a[1]*b[1],r**n*a[2]*b[2]*m/2); N=2/m
    if kind=='T':
        f=lambda x:(0,0,r**(-n/2)*x); ip=lambda a,b:(0,0,r**n*a[2]*b[2]); N=sp.Integer(1)
    if kind=='S':
        def f(x):
            a=r**(-n/2-2)*x                                       # K_nn
            b=r**(1-n)*(d(r**n*a)+r**(n-1)*a)/la                  # radial divergence: K_nA = b DY
            e=(r**(-n)*d(r**(n+1)*b)-a/n)*n/((n-1)*(la-n))        # angular divergence: tracefree part e (DDY+..)
            return (a,b,e)
        ip=lambda a,b:(r**n*a[0]*b[0],2*r**n*la*a[1]*b[1],r**n*(a[0]*b[0]/n+a[2]*b[2]*sp.Rational(1)*(n-1)/n*la*(la-n)))
        N=sp.factor(sp.expand(sum(ip(f(p[0]),f(p[0])))).coeff(p[2],2))
    P=p[0]; G=D(P); x=f(P); y=f(G); sq=ip(x,x); T=sum(sq)
    if kind=='V': kK=(d(P)**2+LL*P**2/r**2)/2; kh=G**2/8
    if kind=='T': kK=P**2/2; kh=(d(P)**2+LL*P**2/r**2)/8
    if kind=='S': kK=G**2/2; kh=(d(G)**2+LL*G**2/r**2)/8
    w,B=primitive(T/N*beta/2-beta*kK); ed=B.subs(r,R)
    if kind=='S': ed-=(R**n*x[0].subs(r,R))**2/(2*l*(l-1)*R**(n-2))/N     # edge free in time: min over tau
    print(kind,'n =',n,' norm',sp.factor(N)); print('   K data: bulk',w,'| edge',z(ed),flush=True)
    # metric data: 1/8 beta (dh)^2 = 1/8 beta h.(-lap)h + 1/16 beta lap(h^2)
    hlh=sum(ip(x,y)); w,B=primitive((beta*hlh/8-(n+1)*T/(16*R))/N-beta*kh)
    ed=B+(T/16-(sq[0]+sq[1])/8)/N
    if kind=='S':
        J=(r**(n)*(sp.expand(d(x[0]))/2+(n+2)*x[0]/(2*r)))          # r^n H1, H1 = h_nn'/2 + (n+2)h_nn/(2r)
        ed+=J**2/(2*(la-n)*r**(n-2))/N
    print('   h data: bulk',w,'| edge',z(ed.subs(r,R)),flush=True)
run('V',sp.Integer(2)); run('S',sp.Integer(2)); run('V',n); run('T',n)
