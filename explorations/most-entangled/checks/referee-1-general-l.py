"""Any l, any D=n+2>=4. Quadratic forms modulo total derivatives, exact in l (and n).  S,V,T = scalar, vector, tensor harmonics on S^n.
q = area deficit at fixed volume (4G=1); k = 2 pi int beta T of the radial wave with barrier L(L+1)/r^2, L=l+(n-2)/2.
Prints (q-k)/norm as an integral over r ("bulk") plus an edge value.  p0,p1,p2 = P,P',P".
Run: python referee-1-general-l.py 2 VS     (D=4: V=odd, S=even; seconds)
     python referee-1-general-l.py 4 VTS    (D=6; about a minute.  n=3, S is slow in the h data)"""
import sympy as sp, sys
r,R,l=sp.symbols('r R l',positive=True)
n=sp.symbols('n',positive=True) if len(sys.argv)<2 else sp.Integer(sys.argv[1])
beta=(R**2-r**2)/(2*R); p=sp.symbols('p0:9'); L=l+(n-2)/2; LL=L*(L+1)
def d(f): return sp.diff(f,r)+sum(sp.diff(f,p[i])*p[i+1] for i in range(8))
def D(f): return -d(d(f))+LL*f/r**2
S=sp.simplify
def reduce(f):
    f=sp.expand(f); B=0
    for hi in range(8,0,-1):
        for lo in range(hi-1,-1,-1):
            c=S(f.coeff(p[hi],1).coeff(p[lo],1))
            if c==0: continue
            b=c*p[lo]**2/2 if lo==hi-1 else c*p[hi-1]*p[lo]
            B+=b; f=sp.expand(f-d(b))
    return S(f),S(B)
P=p[0]
def tens(kind,x):
    """squares over nY of (nn, nA, AB) of the TT tensor built from the function x, times r^n; plus K_rr, b, trace_AB"""
    if kind=='V':   # K_rA=f X_A, K_AB=g D_(A X_B); f=r^{-n/2} x; -Lap X=(l(l+n-1)-1)X
        m=(l-1)*(l+n); f=r**(-n/2)*x; g=2*r**(2-n)*d(r**n*f)/m
        return (0,f,g),lambda u,v:(0,2*r**(n-2)*u[1]*v[1],r**(n-4)*u[2]*v[2]*m/2)
    if kind=='T':
        f=r**(2-n/2)*x
        return (0,0,f),lambda u,v:(0,0,r**(n-4)*u[2]*v[2])
    la=l*(l+n-1); a=r**(-n/2-2)*x; c=-a*r**2/n
    b=d(r**n*a)-r**(n-1)*S(n*c/r**2)*1            # D^j K_jr=0: r^-n (r^n a)' - la b/r^2 - tr/r=0, tr=n c/r^2
    b=S(b*r**(2-n)/la)
    # D^j K_jA=0: r^-n (r^n b)' + c/r^2 - d*(n-1)/n*(la-n)/r^2 = 0
    e=(r**(2-n)*d(r**n*b)+c)*n/((n-1)*(la-n))
    return (a,b,c,e),lambda u,v:(r**n*u[0]*v[0],2*r**(n-2)*la*u[1]*v[1],r**(n-4)*(n*u[2]*v[2]+u[3]*v[3]*(n-1)/n*la*(la-n)))
for kind in sys.argv[2] if len(sys.argv)>2 else 'VTS':
    x,ip=tens(kind,P); y,_=tens(kind,D(P)); h2=ip(x,x); T=sum(h2); G=D(P)
    top=2 if kind=='S' else (1 if kind=='V' else 0)
    norm=sp.factor(S(sp.expand(T).coeff(p[top],2)))
    if kind=='V': kK=norm*beta*(d(P)**2+LL*P**2/r**2)/2; kh=norm*beta*G**2/8
    if kind=='T': kK=norm*beta*P**2/2; kh=norm*beta*(d(P)**2+LL*P**2/r**2)/8
    if kind=='S': kK=norm*beta*G**2/2; kh=norm*beta*(d(G)**2+LL*G**2/r**2)/8
    print(kind,'norm',norm)
    bulk,B=reduce(T*beta/2-kK); edge=S(B.subs(r,R))
    if kind=='S': edge-= (R**n*x[0])**2/(2*l*(l-1)*R**(n-2)) ; edge=S(edge.subs(r,R))
    print('  K data: bulk',sp.factor(bulk/norm),' edge',sp.factor(edge/norm))
    # h data. d=n+1 flat space, d_i d_j beta=-delta/R, d_n beta=-1 at the edge
    hLh=sum(ip(x,y)); lap=-(n+1)/R; q=sp.Rational
    # beta*R2, R2 = 3/4 (dh)^2 + h.lap h - 1/2 d_k h_ij d_i h_kj  (TT)
    #  (dh)^2 -> 1/2 lap(h^2)+ h.(-lap)h ; int beta lap(h^2)= lap int h^2 + edge h^2
    bR2=q(3,4)*(lap*T/2+beta*hLh)-beta*hLh+T/(2*R); eR2=q(3,8)*T-(h2[0]+h2[1]/2)/2
    trA=(n*x[2]/r**2 if kind=='S' else 0); A2=r**n*trA**2/8-h2[2]/4
    tot=bR2/2+(n/R)*T/4; ed=eR2/2+A2
    if kind=='S':
        J=d(r**n*trA/2)+l*(l+n-1)*x[1]*r**(n-2); ed+=-J**2/(2*(l*(l+n-1)-n)*r**(n-2))
    bulk,B=reduce(-tot-kh)
    print('  h data: bulk',sp.factor(bulk/norm),' edge',sp.factor(S(sp.expand((B-ed).subs(r,R)))/norm),flush=True)
