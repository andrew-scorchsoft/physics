"""Shear of a flat light cone under an odd TT wave, against the radial wave phi that carries the vacuum's modular flow.
Exact polynomial solutions, l=2,3.  Cone from the tip t=-R: t=r-R, affine parameter u=r, generator v=d_t+d_r.
S_AB=u^-1 gamma_AB obeys R_uAuB=-1/2 u (S''-...)  i.e. on S=u^s: R_uAuB=-1/2 s(s-1) u^(s-1).  Claim: S=c (s+1)/(s-1) phi_s, any l."""
import sympy as sp
t,r,th,ph=sp.symbols('t r theta phi'); co=(t,r,th,ph); R=1
g=sp.diag(-1,1,r**2,r**2*sp.sin(th)**2); gi=g.inv()
Ga=[[[sum(gi[i,m]*(sp.diff(g[m,j],co[k])+sp.diff(g[m,k],co[j])-sp.diff(g[j,k],co[m])) for m in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
def cov(T,rank):   # covariant derivative, new index last ; T dict-like function of index tuples
    import itertools; out={}
    for idx in itertools.product(range(4),repeat=rank):
        for k in range(4):
            v=sp.diff(T[idx],co[k])
            for p in range(rank):
                for m in range(4):
                    if Ga[m][idx[p]][k]!=0:
                        j=list(idx); j[p]=m; v-=Ga[m][idx[p]][k]*T[tuple(j)]
            out[idx+(k,)]=v
    return out
for l in (2,3):
    lam=l*(l+1); mu=lam-2; Y=sp.legendre(l,sp.cos(th)); X=sp.sin(th)*sp.diff(Y,th); Xtp=(sp.diff(X,th)-2*sp.cot(th)*X)/2
    # solution P_h with P_tt=P_rr-lam P/r^2, starting from r^(l+1+2k), odd and even in t
    D=lambda f: sp.expand(sp.diff(f,r,2)-lam*f/r**2)
    Ph=0; cs=sp.symbols('a0:6'); i=0
    for k in range(3):
        for par in (0,1):
            f=r**(l+1+2*k); n=par; tot=0
            while f!=0: tot+=f*t**n/sp.factorial(n); f=D(f); n+=2
            Ph+=cs[i]*tot; i+=1
    phi=sp.expand(sp.diff(Ph,t)/2)
    F=r*Ph; h={(a,b):sp.Integer(0) for a in range(4) for b in range(4)}
    h[1,3]=h[3,1]=Ph/r*X; h[2,3]=h[3,2]=2*sp.diff(F,r)/mu*Xtp
    d2=cov(cov(h,2),3)      # h_ab;c;d
    def Riem(a,b,c,d): return (d2[a,d,b,c]+d2[b,c,a,d]-d2[b,d,a,c]-d2[a,c,b,d])/2
    v=(1,1,0,0); E=sum(v[a]*v[c]*Riem(a,2,c,3) for a in (0,1) for c in (0,1))
    E=sp.simplify(E/Xtp); E=sp.expand(sp.simplify(E.subs(th,sp.Rational(7,10))) if E.has(th) else E)
    u=sp.symbols('u'); Ec=sp.expand(sp.simplify(E.subs(t,r-R)).subs(r,u)); pc=sp.expand(phi.subs(t,r-R).subs(r,u))
    pp,ee=sp.Poly(pc,u),sp.Poly(sp.expand(Ec*u),u)
    print('l',l,[ (s,sp.simplify(ee.coeff_monomial(u**s)/pp.coeff_monomial(u**s)/(-sp.Rational(1,2)*s*(s-1))*sp.Rational(s-1,s+1))) for s in range(1,l+7) if pp.coeff_monomial(u**s)!=0 and s>1])
u,s,q=sp.symbols('u s q')
# identity: w (phi'+phi/u)^2 = w phi'^2 + phi^2/u + total derivative, w=u-u^2/R
f=sp.Function('f')(u); w=u-u**2; print(sp.simplify(w*(sp.diff(f,u)+f/u)**2-w*sp.diff(f,u)**2-f**2/u-sp.diff(w*f**2/u,u)))
