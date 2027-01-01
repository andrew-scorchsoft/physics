"""Independent DD disk Wick sum with exact contour residues. See PAIR.md."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
import sympy as s

z,a,b,d,t=s.symbols('z a b d t')
# p, k, l_p, l_k
gram=s.Matrix([[0,z,1,b],[z,0,a,1],[1,a,0,d],[b,1,d,0]])
# positions 1, -1, y, -y, A, B.  Represent factors by edges.
def sign(i):
    return (-1)**(i%2)

def binom(n,k):
    return comb(n,k) if n>=0 else sign(k)*comb(k-n-1,k)

def orient(powers):
    c=1
    out=defaultdict(int)
    for i,j,n in powers:
        assert i!=j
        if i>j: i,j=j,i; c*=sign(n)
        out[i,j]+=n
    return c,tuple(sorted((i,j,n) for (i,j),n in out.items() if n))

@lru_cache(None)
def residue(m,centre,powers):
    """Residue at Z_m=Z_centre, allowing arbitrary pole order."""
    if m==3:
        # express in 2,y,1-y,1+y
        c=i=j=k=h=0
        for u,v,n in powers:
            if u in (0,2) and v==u+1:
                h+=n
                if u==2:i+=n
            else:
                if u==1:c+=n
                if (u+v)%2==0:j+=n
                else:k+=n
        return {(i,j,k):sign(c)*s.Integer(2)**h}
    left=[]; tail=[]; degree=-1
    for u,v,n in powers:
        if v!=m:left.append((u,v,n))
        elif u==centre:degree-=n
        else:tail.append((u,n))
    # (Z_u-Z_m)^n=(Z_u-Z_c)^n sum_k binom(n,k)(-delta/(Z_u-Z_c))^k
    result=defaultdict(int)
    def expand(r,rem,c):
        if r==len(tail):
            if rem:return
            sg,ex=orient(left)
            for key,val in residue(m-1,0,ex).items():result[key]+=c*sg*val
            return
        u,n=tail[r]
        for k in range(rem+1):
            f=binom(n,k)
            if f:
                left.append((u,centre,n-k))
                expand(r+1,rem-k,c*sign(k)*f)
                left.pop()
    expand(0,degree,sign(degree+1))
    return dict(result)

def pairings(indices):
    if not indices:
        yield 1,()
        return
    u,*v=indices
    for j,w in enumerate(v):
        for c,rest in pairings(v[:j]+v[j+1:]):
            yield c*sign(j),((u,w),)+rest

def projector(i,ref):
    yield 1,None
    if ref:
        yield -1,(i,i+2)
        yield -1,(i+2,i)

@lru_cache(None)
def tensor(refs,spin,wires,qs):
    """A delta joins two nodes. Free cycles give 10, paths give scalar products."""
    out=0
    for choice in product(*(projector(i,refs[i]) for i in spin)):
        edges=list(wires)
        ends={}
        for i,(_,pair) in zip(spin,choice):
            if pair is None: edges.append((2*i,2*i+1))
            else:ends.update({2*i:pair[0],2*i+1:pair[1]})
        if qs is None:edges.append((4,5))
        elif qs:ends.update({4:qs[0],5:qs[1]})
        f=prod(c for c,_ in choice)
        while edges:
            u,v=edges.pop()
            while u!=v and v not in ends:
                j=next(j for j,e in enumerate(edges) if v in e)
                x,h=edges.pop(j)
                v=h if v==x else x
            if u==v:f*=10
            elif u in ends:f*=gram[ends[u],ends[v]]
            else:ends[u]=ends[v]
        out+=f
    return s.expand(out)

def ghost_pairs(fields):
    """Fermionic Wick contraction of eta, partial xi.  Extra +1 means d eta."""
    if not fields:
        yield 1,[]
        return
    (q,u),*rest=fields
    for j,(r,v) in enumerate(rest):
        if (q<0)==(r<0):continue
        x,h=(v,u) if q<0 else (u,v)
        extra=max(q,r)
        degree=1 if min(q,r)==-2 else 2  # xi vs dxi
        coef=sign(j)*(-1 if q<0 else 1)*(-degree if extra else 1)
        for c,pw in ghost_pairs(rest[:j]+rest[j+1:]):
            yield coef*c,[(x,h,-degree-extra)]+pw

def contributions(refs,wall=False):
    # each leg M for reflected matter or index of the partial xi
    for m,n in product(*[('M',) if ref else ('M',2*i,2*i+1) for i,ref in enumerate(refs)]):
        spin=tuple(i for i,f in enumerate((m,n)) if f=='M')
        phi={}; slots=[]; ghosts=[]
        for i,f in enumerate((m,n)):
            if f=='M':
                slots.extend((2*i,2*i+1))
                phi.update({2*i:-1,2*i+1:-1})
            else:
                ghosts.extend([(-1,f),(0,f^1)])
                phi[f]=-2
        if wall:
            # X(A) xi(B) V_p V_k. Only b eta terms of X survive.
            phi[4]=2
            base=[(u,v,-phi[u]*phi[v]) for u,v in combinations(phi,2)]
            bc=[(u,v,1) for u,v in combinations(range(4),2)]+[(4,u,-1) for u in range(4)]
            for derivative in (0,1):
                for cg,gh in ghost_pairs([(1-derivative,4),(-2,5)]+ghosts):
                    for cf,pairs in pairings(slots):
                        pw=base+bc+gh+[(u,v,-1) for u,v in pairs]
                        yield cg*cf*tensor(refs,spin,pairs,()),pw,None,4 if derivative else None
            continue
        # Each reflected matter vertex has sign + once e^-phi's are collected.
        for C in (None,4,5): # FF, cA bB, bA cB
            D=9-C if C else None
            phi2=dict(phi)
            if C:phi2.update({C:0,D:2})
            else:phi2.update({4:1,5:1})
            base=[(u,v,-phi2[u]*phi2[v]) for u,v in combinations(phi2,2)]
            for removed in ([2,3,5] if C==5 else [2,3]):
                cs=[0,1]+([C] if C else [])+[2,3]
                cs.remove(removed)
                bc=[(u,v,1) for u,v in combinations(cs,2)]
                if C:bc.extend((D,u,-1) for u in cs)
                # B_y is to the left of X_B and the second dilaton.
                # For removed=5 its c is in X_B and the remaining dxi is odd.
                if C:
                    # group order b, c..., dxi(C), eta(D), leg ghosts
                    # C4 D5: c dxi b eta -> b c dxi eta (+)
                    # D4 C5: b eta c dxi -> b c dxi eta (+)
                    # D4 (C5 c removed): b eta dxi -> b dxi eta (-)
                    orient_pc=-1 if removed==5 else 1
                else:orient_pc=-1 # FF: move second e^phi through first psi
                for derivative in ([0,1] if C else [0]):
                    ghostword=([(-1,C),(1-derivative,D)] if C else [])+ghosts
                    for cg,gh in ghost_pairs(ghostword):
                        for cf,pairs in pairings(([] if C else [4,5])+slots):
                            pw=base+bc+gh+[(u,v,-1) for u,v in pairs]
                            co=orient_pc*cg*cf
                            if C:
                                yield co*tensor(refs,spin,pairs,()),pw,removed,D if derivative else None
                            else:
                                yield co*tensor(refs,spin,pairs,None),pw+[(4,5,-2)],removed,None
                                for u,v in product(range(4),repeat=2):
                                    yield co*sign(u+v)*tensor(refs,spin,pairs,(u//2,v//2))/2,pw+[(4,u,-1),(5,v,-1)],removed,None

def density(refs,side,wall=False,collar=False):
    """Return exact f(t) dt before Koba-Nielsen t^z.  side 0=same, 1=opposite."""
    out=defaultdict(int)
    if collar:assert side==1
    centre=2+side
    for coef,terms,removed,deriv in contributions(refs,wall):
        if not coef:continue
        # kernels K(z)=1/(z-w)-1/(z-wbar), or -K'(z) for total derivative.
        # the velocity of a removed PCO c is B/y = sign(side)+(B-centre)/y.
        for i,j in product(range(2),repeat=2):
            pre=coef*sign(i+j+side)
            mirror=0 if collar and j==0 else 2+j
            powers=terms+[(4,i,-1-(deriv==4)),(5,mirror,-1-(deriv==5))]
            velocities=[(1,0,[])]
            if removed==5:
                velocities=[(sign(side),0,[]),(1,-1,[(5,centre,1)])]
                if collar:
                    # B moves at fixed (B+1)/(t(B-1)).  v=(B^2-1)/(1-y^2).
                    velocities=[(1,0,[(5,0,1),(5,1,1),(0,2,-1),(0,3,-1)])]
            for vel,dy,extra in velocities:
                sg,pw=orient(powers+extra)
                for (h,k,l),v in residue(5,centre,pw).items():
                    out[h+dy,k,l]+=sg*vel*pre*v
    # 1/8 from the two dilatons, |dy/dt|=2/(1+t)^2
    terms=[(h,k,-h-k-l-2*int(not wall),s.Integer(2)**(k+l+int(not wall))*s.expand(c)/8)
           for (h,k,l),c in out.items() if c!=0]
    i,j,r=[min(w) for w in list(zip(*terms))[:3]]
    result=sum(c*(1-t)**(h-i)*t**(k-j)*(1+t)**(l-r) for h,k,l,c in terms)
    return s.factor(s.expand(result)*(1-t)**i*t**j*(1+t)**r)


def auxiliary():
    """Kappa^1 at 0, one external leg, one PCO. Return couplings times sqrt(8)."""
    x=s.Symbol('x')
    bc=-2/(x**2*(x**2-1))
    values={}
    for side in (1,-1):
        kernel=2*side/(x**2-1)
        def piece(phi,eta):
            f=bc*phi*(kernel*eta.diff(x)-kernel.diff(x)*eta)
            return s.residue(s.cancel(f),x,side)
        trace=piece((x*x-1)**2*x**4/4,1/x**2)
        ghost=[piece(x**4*(x-u)**4,1/(x-u)**2-1/(4*x**2)) for u in (1,-1)]
        assert trace==-side and ghost==[side,side]
        for ref in (0,1):
            values[ref,side]=(10-2*ref)*trace+(1-ref)*sum(ghost)
            assert values[ref,side]==-8*side
    return values

def check():
    # Compare rational forms BEFORE integration or fixing any momentum.
    aux=auxiliary()
    common=z*(1+t**2)/(t*(1-t**2))
    def D(f):
        return z*f/t+f.diff(t)
    for refs in product(range(2),repeat=2):
        u,v=refs
        prim={}
        wall={}
        for side in (0,1):
            h=sign(side)
            contact=-4*h-2*(u*a+v*b)
            x=1-t**(-2*h)
            F=contact+h*(u*v*(3+a*b+z*d)*x-7*(1-u)*(1-v)*x**2)/4
            f=density(refs,side)
            assert s.cancel(f+4*common-D(F))==0
            prim[side]=F
            wall[side]=density(refs,side,wall=True)
            kappa=aux[u,1]*aux[v,h]/16
            assert s.expand(F.subs(t,1)+kappa)==-2*(u*a+v*b)
        assert s.cancel(wall[0]-wall[1]+prim[0]-prim[1])==0
        # Independent calculation in a closed plumbing chart.
        wc=density(refs,1,wall=True,collar=True)
        shift=s.factor(wc-wall[1])
        assert s.expand(shift-(1-v)*t**2*(u+(1-u)*(3-t**2)/2))==0
        fc=density(refs,1,collar=True)
        for side in (0,1):
            assert s.cancel(fc+4*common-D(prim[side]-wc+wall[side]))==0
        print('references',refs,'bulk, wall, collar and auxiliary OK')
    return prim

def quadrature():
    """Exact angular answer on D392's y grid, plus independent quadrature at z=5."""
    import numpy as np
    def panel(edges,n):
        q,w=np.polynomial.legendre.leggauss(n)
        x,h=np.array(edges[:-1]),np.array(edges[1:])
        return ((x+h)[:,None]/2+(h-x)[:,None]*q/2).ravel(),((h-x)[:,None]*w/2).ravel()
    eps=1/900
    T=(1-eps)/(1+eps)
    u,wu=panel(np.linspace(np.log(eps),np.log(.5),1+int(np.log(.5/eps)/1.2)),9)
    r,wr=panel([0,.25,np.sqrt(.5)],9)
    yy=np.r_[np.exp(u),1-r*r]
    w=np.r_[wu*np.exp(u),2*r*wr]
    tt=(1-yy)/(1+yy)
    # Minus the sum of side densities and minus 8 I, as in D392.
    residual=s.cancel(-density((0,0),0)-density((0,0),1)-8*z*(1+t**2)/(t*(1-t*t)))
    for zz in (3,5):
        fun=s.lambdify(t,s.cancel(t**zz*residual.subs(z,zz)),'numpy')
        raw=sum(fun(tt)*w*2/(1+yy)**2)
        exact=7*T**zz*((1-T**(-2))**2-(1-T**2)**2)/4
        print('z',zz,'raw',raw,'continued at fixed cutoff',exact)
        if zz==3:
            assert -1.15e6<raw<-1.149e6
            # Check against the matched seam with a separate integration variable.
            # collar subtracted integral is regular. The wall restores the side.
            wc=density((0,0),1,True,True)
            fc=density((0,0),1,False,True)
            base=4*z*(1+t**2)/(t*(1-t*t))
            for side in (0,1):
                fb=density((0,0),side)
                wb=density((0,0),side,True)
                def normal(f):
                    return s.lambdify(t,s.cancel(t**zz*f.subs(z,zz)),'numpy')
                for seam in (.125,.4,.75):
                    q,wq=panel([0,seam],24)
                    p,wp=panel([seam,T],48)
                    val=sum(wq*normal(fc+base)(q))+sum(wp*normal(fb+base)(p))
                    val+=normal(wc-wb)(seam)
                    h=sign(side)
                    target=T**zz*(-4*h-7*h*(1-T**(-2*h))**2/4)
                    assert abs(val-target)<2e-11
        else:
            assert abs(raw-exact)<1e-10
    print('matched seams and convergent domain OK')

if __name__=='__main__':
    check()
    quadrature()
