"""Marked face, contact, and long-cylinder checks in the conventions of D411."""
import sympy as s
import mpmath as mp

def strip():
    y,T,r,a=s.symbols("y T r a",positive=True)
    t,u=s.symbols('t u',positive=True)
    i=s.I
    z=i*y*(1+r*t)/(1-r*t)
    zb=-i*y*(1+r/t)/(1-r/t)
    def pole(w):
        return 1/(w-i*y)-1/(w+i*y)
    assert s.cancel(i*t*(pole(z)*z.diff(t)+pole(zb)*zb.diff(t)))==2*i
    assert s.simplify(4*s.pi*i*a*(i/(2*a))*(-1/(2*s.pi*i)))==-i
    fp=-i*sum((w-i)*(w+i)*(2*i) for w in (i*y,-i*y))
    assert s.expand(fp)==4*(1-y*y)
    assert s.diff((1+u)**10/(1+u)**2,u).subs(u,0)==8
    # Transverse polarisation. The shifted mean is parallel to the hard k.
    variance=-s.diff((a*T)**(-s.Rational(1,2)),T)/(a*(a*T)**(-s.Rational(1,2)))
    heat=s.cancel(fp*(10-2)/4*(1/(4*y*y)+4*a*variance/(1-y*y)**2)*T**-5)
    x1,x2=s.Rational(1,3),s.Rational(1,2)
    expected=2*(s.Rational(5,24)*(s.Rational(1,3)**4-s.Rational(1,5)**4)
                +s.Rational(4,5)*s.log(s.Rational(3,2))*(s.Rational(1,3)**5-s.Rational(1,5)**5))
    integrand=s.lambdify((y,T),heat,"mpmath")
    mp.mp.dps=28
    result=mp.quad(lambda x:mp.quad(lambda b:integrand(x,b),[3,5]),[mp.mpf(1)/3,mp.mpf(1)/2])
    assert abs(result-mp.mpf(str(s.N(expected,25))))<mp.mpf('1e-24')
    prim=2*(s.Rational(5,24)*T**-4+s.Rational(4,5)*s.log(s.Rational(3,2))*T**-5)
    raw=s.integrate(heat,(y,x1,x2))
    assert s.simplify(s.expand_log(raw+prim.diff(T),force=True))==0
    print('oriented NSNS heat coefficient (stripped):',result)

def boundary():
    K,S,L,t=s.symbols('K S L t',positive=True)
    assert s.simplify(s.integrate(K*s.exp(-t*K),(t,0,S))+s.exp(-S*K))==1
    # Hard bridge with Lorentzian continuation. Model the resonant
    # eigenvalue on a patch exactly as a submersion k.q=u/R.
    R,e,u=s.symbols("R e u",positive=True)
    ratio=(u/R)/(u/R-s.I*e)
    assert s.limit(s.limit(ratio,e,0),R,s.oo)==1
    assert s.limit(s.limit(ratio,R,s.oo),e,0)==0
    assert s.simplify(ratio+(-s.I*e)/(u/R-s.I*e))==1
    # Smooth packet where K=q² is Euclidean. S=R² keeps a finite seam.
    # Normalised e^(-u²) in ten dimensions gives <exp(-S u²/R²)>.
    seam=(1+S/R**2)**-5
    assert seam.subs(S,R**2)==s.Rational(1,32)
    assert s.limit(s.limit(seam,S,s.oo),R,s.oo)==0
    assert s.limit(s.limit(seam,R,s.oo),S,s.oo)==1
    # A bubble with a common repeated first momentum, fixed long edge.
    assert s.simplify(s.integrate((S+t)**-5,(t,L,s.oo))-(L+S)**-4/4)==0
    assert s.simplify(s.integrate(t*(S+t)**-5,(t,0,s.oo))-1/(12*S**3))==0
    assert s.integrate(t**2*t**-5,(t,S,s.oo))==1/(2*S**2)
    print("both contact orders and joint seam 1/32, doubled bubble passed")

def corners():
    # Labelled cubical faces. Two different end restrictions anticommute.
    from itertools import combinations, product
    from collections import Counter
    for n in (2,3,4):
        terms=Counter()
        for i,j in combinations(range(n),2):
            for left,right in product([-1,1],repeat=2):
                for a,b in ((i,j),(j,i)):
                    terms[i,j,left,right]+=(-1)**(a+b-int(a<b))*left*right
        assert not any(terms.values())
    print("labelled boundary of boundary passed")

if __name__=="__main__":
    strip()
    boundary()
    corners()
