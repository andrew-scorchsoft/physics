"""Free cyclic-word certificate for the SU(k) width Ward identities.
Python 3 standard library only. No finite-rank matrix identities are used.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product

# Atoms are tuples. X,a,D are even square matrices and l,h are odd ones.
# w,m are rows, b,n are columns. m,n are odd. Entries supercommute.
def odd(atom):
    return atom[0] in ("l","h","m","n")

def collect(items):
    d=defaultdict(int)
    for word,coef in items:
        d[word]+=coef
    return {w:v for w,v in d.items() if v}

def add(*terms):
    def stream():
        for term in terms:
            k,p=term if isinstance(term,tuple) else (1,term)
            for word,coef in p.items():
                yield word,k*coef
    return collect(stream())

def mul(*terms):
    r={():1}
    for term in terms:
        r=collect((a+b,x*y) for a,x in r.items() for b,y in term.items())
    return r

def bracket(x,y):
    # Always used with at least one even argument.
    return add(mul(x,y),(-1,mul(y,x)))

def cyclic(p):
    """Identify graded cyclic permutations. A negative self-rotation is zero."""
    def stream():
        for word,coef in p.items():
            for a,b in zip(word,word[1:]+word[:1]):
                assert (a[0] in ("b","n")) == (b[0] in ("w","m")),word
            degree=sum(map(odd,word))
            signs={}
            prefix=0
            for i,atom in enumerate(word):
                w=word[i:]+word[:i]
                s=(-1)**(prefix*(degree-prefix))
                if w in signs and signs[w]!=s:
                    break
                signs[w]=s
                prefix+=odd(atom)
            else:
                w=min(signs)
                yield w,coef*signs[w]
    return collect(stream())

def derive(op,p,isodd=True):
    def stream():
        for word,coef in p.items():
            parity=0
            for i,atom in enumerate(word):
                for w,v in op.get(atom,{}).items():
                    assert (sum(map(odd,w))-odd(atom)-int(isodd))%2==0
                    yield word[:i]+w+word[i+1:],coef*v*(-1)**parity
                parity+=isodd*odd(atom)
    return collect(stream())

def check(lhs,rhs,label):
    diff=cyclic(add(lhs,(-1,rhs)))
    if diff:
        raise AssertionError((label,len(diff),list(diff.items())[:4]))

def elt(*atom):
    return {(atom,):1}

R=range(2)
T=range(4)
pairs=list(combinations(T,2))

def X(A,B,up=False):
    if A==B: return {}
    p=pairs.index(tuple(sorted((A,B))))
    s=1 if A<B else -1
    if up:
        s*= (1,-1,1,1,-1,1)[p]
        p=5-p
    return add((s,elt("X",*pairs[p])))

def a(s,t):return elt("a",s,t)
def D(s,t):return elt("D",min(s,t),max(s,t))
def l(t,A):return elt("l",t,A)
def h(s,A):return elt("h",s,A)
def w(t):return elt("w",t)
def b(t):return elt("b",t)
def m(A):return elt("m",A)
def n(A):return elt("n",A)

def N(i,j):
    return add(bracket(a(0,i),a(1,j)),bracket(a(0,j),a(1,i)),
               (-2,mul(b(i),w(j))),(-2,mul(b(j),w(i))))

def con(U,V):
    return add(*[((-1)**(i+j),mul(U(i,j),V(1-i,1-j))) for i,j in product(R,R)])

def actions():
    vector=[(-1,con(D,D))]
    hyper=[(2,con(N,D))]
    for i,j in pairs:
        for u,v in pairs:
            vector.append((16,mul(bracket(X(i,j),X(u,v)),bracket(X(i,j,True),X(u,v,True)))))
        hyper.extend((32*(-1)**t,mul(w(t),X(i,j),X(i,j,True),b(1-t))) for t in R)
        for s,t in product(R,R):
            hyper.append((-8*(-1)**(s+t),
                       mul(bracket(X(i,j),a(s,t)),bracket(X(i,j,True),a(1-s,1-t)))))
    for A,B in permutations(T,2):
        hyper.append((-1,mul(m(B),X(A,B),n(A))))
        for t in R:
            vector.append(((-1)**t,mul(l(t,A),bracket(X(A,B,True),l(1-t,B)))))
            hyper.append(((-1)**t,mul(h(t,A),bracket(X(A,B),h(1-t,B)))))
    for t,A in product(R,T):
        hyper.append(((-1)**t,mul(l(1-t,A),b(t),m(A))))
        hyper.append(((-1)**t,mul(l(1-t,A),n(A),w(t))))
        for s in R:
            hyper.append(((-1)**(s+t),mul(bracket(h(s,A),a(1-s,t)),l(1-t,A))))
    return cyclic(add(*vector)),cyclic(add(*hyper))

def charge(A,t):
    r,sign=1-t,2*t-1
    g={("w",r):m(A),("b",r):n(A)}
    for s in R:
        g["a",s,r]=add((2,h(s,A)))
    for B,C in pairs:
        if A in (B,C):
            g["X",B,C]=add((sign if A==B else -sign,l(t,B+C-A)))
    for B in T:
        x=X(A,B,True)
        g["m",B]=add((-64*sign,mul(w(t),x)))
        g["n",B]=add((64*sign,mul(x,b(t))))
        for s in R:
            g["h",s,B]=add((32*sign,bracket(x,a(s,t))))
            g["l",s,B]=add((8*sign*(A==B),D(s,t)),
                *[(32*(s==r),bracket(X(A,C,True),X(B,C))) for C in T])
    for u,v in [(0,0),(0,1),(1,1)]:
        g["D",u,v]=add(*[(-4*(i==r),bracket(X(A,B,True),l(j,B)))
                          for B in T for i,j in [(u,v),(v,u)]])
    return g

V,Sh=actions()
Q=[charge(A,t) for t in (1,0) for A in (0,1)]
for op in Q:
    assert all(not any(k in word for word in z) for k,z in op.items())
    check(derive(op,V),{},"vector invariance")
    check(derive(op,Sh),{},"hyper invariance")
    for i,j in product(R,R):
        check(derive(op,D(i,j)),{},"central invariance")
print("Four divergence-free charges preserve all action pieces.")

c=X(0,1)
phi=X(2,3)
H=add(mul(w(0),b(1)),(-1,mul(w(1),b(0))),
      (F(1,2),mul(a(0,0),a(1,1))),(-F(1,2),mul(a(1,0),a(0,1))))

def chain(indices,poly):
    for i in reversed(indices):
        poly=derive(Q[i],poly)
    return poly

def top(poly):
    return chain((0,1,2,3),poly)

def E(poly):
    return derive({("X",0,1):phi},poly,False)

def delta(s,t,poly):
    op={("a",1-s,1-t):add(((-1)**(s+t),phi))}
    for C in (2,3):
        op["h",1-s,C]=add((F((-1)**(1+s+C),2),l(t,5-C)))
    return derive(op,poly,False)

def A(s,t):return mul(c,a(s,t))
def L(s,t):return mul(a(s,t),D(t,t))

check(top(mul(c,c)),add((-64,V)),"vector kinetic")
check(top(H),add((-128,E(Sh))),"hyper variation")
check(chain((3,2,1,0),H),top(H),"reversed hyper descent")
check(E(mul(c,c)),add((2,mul(c,phi))),"E W")
for s in R:
    for t in R:
        check(delta(s,t,V),{},"shift vector independence")
        check(top(A(s,t)),add((128,delta(s,t,Sh))),"mixed descent")
        pair=(0,1) if t else (2,3)
        check(chain(pair,A(s,t)),add((-8,L(s,t))),"two-charge descent")
        for u in pair:
            check(derive(Q[u],L(s,t)),{},"closed factor")
        for u in pair:
            check(derive(Q[u],top(A(s,t))),{},"mixed Leibniz term")
        check(chain((2,3) if t else (0,1),L(s,t)),
              add((F(-1,8),top(A(s,t)))),"opposite two-charge descent")
        check(chain((3,2) if t else (1,0),L(s,t)),
              add((F(1,8),top(A(s,t)))),"reversed order")
    check(delta(1-s,1,A(s,0)),add(((-1)**s,mul(c,phi))),"first shift")
    check(delta(1-s,1,delta(s,0,Sh)),add((F((-1)**(s+1),4),E(V))),
          "double shift")
print("All single-trace descent, reversed-order and Schwinger identities hold over Q.")
