"""Independent D407 soft dilatino disc checks. Python 3, sympy."""
from sympy import I, Matrix, eye, zeros, diag, pi, symbols, simplify, limit, integrate, Rational
from sympy import kronecker_product as kron
from itertools import product

X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
G = [kron(*([Z]*j+[g]+[eye(2)]*(4-j))) for j in range(5) for g in [X,Y]]
O = eye(32)
def slash(p):
    return sum((g*u for g,u in zip(G,p)),zeros(32))
def v(*args):
    return Matrix([*args]+[0]*(10-len(args)))
def same(a,b):
    assert (a-b).applyfunc(simplify).is_zero_matrix
for j,r in product(range(10), repeat=2):
    same(G[j]*G[r]+G[r]*G[j], 2*int(j==r)*O)
p=v(1,I)
ell=v(1,-I)/2
P,L=map(slash,(p,ell))
ix=[i for i in range(32) if i.bit_count()%2==0]
odd=[i for i in range(32) if i not in ix]
def ch(A): return A.extract(ix,ix)
LP=ch(L*P)
assert LP.rank()==8 and LP**2==2*LP
assert (2*eye(16)+LP).eigenvals()=={2:8,4:8}
E=eye(10)-ell*p.T-p*ell.T
assert E.trace()==8
def probe(k,m):
    s=p.dot(k)
    K,M=map(slash,(k,m))
    assert k.dot(k)==m.dot(m)==0 and k.dot(m)==1 and s!=0
    U=Matrix.hstack(*K[:,ix].nullspace())
    assert U.shape==(16,8)
    lam=O[:,ix]*U
    u=[(g-k[j]*M)*lam for j,g in enumerate(G)]
    z=zeros(32,8)
    for j in range(10):
        same(K*u[j],z)
    same(sum((g*q for g,q in zip(G,u)),z),8*lam)
    same(sum((q*h for q,h in zip(u,k)),z),z)
    pu=sum((q*h for q,h in zip(u,p)),z)
    # Current on either spin field in the real D,A disc.
    for pol,ve,spin in [(E,128,-64),(eye(10),144,-72)]:
        vc=sp=0
        for (mu,nu),coef in pol.todok().items():
            J=(P*G[mu]-p[mu]*O)/2
            vc+=coef*ch(((P if mu==nu else zeros(32))-p[nu]*G[mu])*K).trace()
            sp+=coef*ch(J*K*G[nu]).trace()
        assert vc==ve*s and sp==spin*s
    nd=ns=nr=nt=nt0=z
    for j in range(10):
        for r in range(10):
            nd=nd+G[r]*G[j]*K*P*G[r]*u[j]
            nr=nr+G[r]*(K+P)*G[j]*P*G[r]*u[j]
        # The two longitudinal scalar picture changes at the trace insertion.
        for mu in range(10):
            f=k[mu]*u[j]+p[j]*u[mu]-(pu if mu==j else z)
            B=k[mu]*O+(P*G[mu]-p[mu]*O)/2
            nt0=nt0+G[j]*B*f/8
            nt=nt+G[j]*(B+p[mu]*O/2)*(f+p[mu]*u[j])/8
        for mu,nu in E.todok():
            f=k[mu]*u[j]+p[j]*u[mu]-(pu if mu==j else z)
            J=(P*G[nu]-p[nu]*O)/2
            ns=ns+E[mu,nu]*G[j]*(k[nu]*O+J)*f/8
    same(nt0,-s*(O+P*M)*lam/2)
    same(nt,s*(O-P*M/2)*lam)
    same(nd,-96*s*lam)
    same(nr,16*s*(6*O+P*M)*lam)
    same(ns,-s*(2*ell.dot(k)*O+P*(L+M)/2)*lam)
    return U
K1=v(1,0,I)
K2=v(1,0,0,I)
U=Matrix.hstack(probe(K1,v(1,0,-I)/2),probe(K2,v(1,0,0,-I)/2))
assert U.det()!=0
for R,target in [(2*eye(16),8),(2*eye(16)+LP,12)]:
    total=0
    for j in range(16):
        B=U.as_mutable()
        B[:,j]=R*U[:,j]
        total+=B.det()/U.det()
    assert total==4*target
    assert simplify((U.inv()*R*U).trace()-total)==0
    assert total+16!=total
print('Mixed RR disc and sphere numerators, NS residues, both rank-eight kernels, determinants pass.')

y,x,s=symbols('y x s',positive=True)
a,b=I*y,-I*y
def gh(r,v,t): return (r-v)*(r-t)*(v-t)
def H(r,v): return ((r-b)*(v-x)+(r-x)*(v-b))/(2*(r-v))
def close(f,at,orientation):
    return simplify(orientation*2*pi*I*limit((x-at)*f,x,at))
ghratio=I*(gh(I,-I,a)+gh(I,-I,b))/gh(a,b,x)
base=close(ghratio,a,1)
assert simplify(base-2*pi*I*(1-y*y)/y**2)==0
assert simplify(-base*I/2/pi-(1-y*y)/y**2)==0
rr=base*(-I/32)*(-12*s)/((a-I)*(-I-b))
assert limit((1-y)*rr/s,y,1)==3*pi/2
for sign in (1,-1):
    Z,W=I*sign,-I*sign
    pref=-sign*I/(4*pi)*gh(W,a,b)/gh(a,b,x)/((Z-b)*(Z-x))
    at=b if sign==1 else a
    sc=close(pref*8*H(Z,W),at,-sign)
    sp=close(pref*(H(W,a)-H(Z,a)),at,-sign)
    assert simplify(sc+((1-y)**2 if sign==1 else 1+y*y)/y)==0
    assert limit(sp,y,0)==0
    print('Stationary side',sign,'scalar',sc,'spin',sp)
    # In the comparison section the hard-current term is common to both sides.
    current=(1/(a-x)-1/(a-W))/gh(W,b,x)
    assert simplify(current+1/((a-x)*(a-W)*(W-b)*(b-x)))==0
    integ=close(simplify(current),a,1)
    kterm=-4*(1-y*y)*(-I/4)*(1/(Z-a)-1/(Z-b))*integ/2
    assert simplify(-kterm/pi-1/(1-y*y))==0
R=(1-y)/(1+y)
assert simplify((R**s).diff(y)+2*s*R**s/(1-y*y))==0
assert limit((1-R**s)/s,s,0).subs(y,0)==0
assert limit(integrate(1/x**2-1,(x,y,1))-(1-y+y*y)/y,y,0)==-1
print('RR sign, NS self, wall, comparison current and endpoint tests pass.')
# Ghost-completion horizontal and one-vertical endpoints
t,h=symbols('t h')
def x_c(z,r):
    f=(gh(t,z,r)/(t-z)).cancel()
    return (f.diff(t)-f/(2*z)).subs(t,z)
gb=I*sum(x_c(I,r)-x_c(-I,r) for r in (a,b))
assert simplify(gb*I/4*pi/(2*I*y**2)/(-pi)-(1-y*y)/(4*y**2))==0
walls=[]
for Z in (I,-I):
    W=-Z
    S=0
    for U in (I,-I):
        V=-U
        r=b if U==I else a
        Q=lambda h:1/(W-h)-1/(a-h)
        QV=Q(V) if V!=W else -1/(W-Z)-1/(a-V)
        D=gh(I,-I,a)*(I-b)*(-I-b)*(a-b)
        BC=D/((t-I)*(t+I)*(t-a)*(t-b))
        ph=(t-U)**4*(t-a)**2*(t-b)*(t-r)/((U-a)**2*(U-b)*(U-r))
        F=BC*ph*(-Q(h)/(U-V)**2+QV/(h-U)**2)
        F=(F.diff(t)+2*F.diff(h)).subs(h,t).cancel()
        val=((t-Z)*F).cancel()
        assert val.subs(t,Z).is_finite
        integral=(val.diff(t)-val/(Z-W)).subs(t,Z)
        out=simplify(I/(4*pi)*pi/(2*I*y**2)*integral)

        S+=out
    assert limit(S+1/(4*y),y,0)==(0 if Z==I else -Rational(1,2))
    walls.append(S)
av=sum(walls)/2-5*(1-y+y*y)/(4*y)
assert limit(av+3/(2*y),y,0)==1
assert limit(3*(1/y-2+y)/2+av,y,0)+Rational(1,2)==-Rational(3,2)
print('A.27 trace, ghost pair, two vertical residues and soft constant pass.')

# D,A phase independent check from the current residues supplied at review.
eke=symbols('eke')
z,w=I,-I
mda=I*(1-y*y)/(8*gh(w,a,b))*(16*eke*(1/(z-a)-1/(z-b))
           +128*s/(z-w)-64*s*(1/(z-a)+1/(z-b)))

assert simplify(mda-(-4*I*s*(1+y*y)/y+2*I*eke)/(1-y*y))==0
print('Mixed scalar phase and vector/spin current traces pass.')
