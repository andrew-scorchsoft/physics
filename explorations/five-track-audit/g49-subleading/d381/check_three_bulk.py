"""Exact checks for THREE-BULK, including both open residues."""
from itertools import permutations
from sympy import Matrix, Poly, cancel, expand, eye, symbols, zeros

def skew(x):
    a,b,c,d,e,f=symbols(x+"0:6")
    return Matrix([[0,a,b,c],[-a,0,d,e],[-b,-d,0,f],[-c,-e,-f,0]])

def pf(N):
    return N[0,1]*N[2,3]-N[0,2]*N[1,3]+N[0,3]*N[1,2]

def dual(N):
    a,b,c,d,e,f=[N[i,j] for i in range(4) for j in range(i+1,4)]
    return Matrix([[0,f,-e,d],[-f,0,c,-b],[e,-c,0,a],[-d,b,-a,0]])

def zero(M):
    assert all(cancel(x)==0 for x in M)

def clifford():
    N,M=skew('N'),skew('M')
    x,y=symbols("X Y")
    i,j=pf(N)/x,pf(M)/y
    A,B=y*N-x*M,j*N-i*M
    s=pf(N+M)-(x+y)*(i+j)
    zero(dual(N)*N+pf(N)*eye(4))
    zero([pf(A)+x*y*s,pf(B)+i*j*s])
    zero(N.T*dual(B)*N+i**2*A+i*s*N)
    zero(N.T*dual(B)*M+i*j*A)
    zero(M.T*dual(B)*M+j**2*A-j*s*M)
    t=symbols("t")
    Q=Matrix([[0,1,0,0],[-1,0,0,0],[0,0,0,t],[0,0,-t,0]])
    zero(Q.T*dual(Q)*Q-t*Q)
    assert pf(Q)==t and Q.subs(t,0).rank()==2

def pure():
    x,y,z,w,u,v,h=symbols("x y z w u v h")
    X,Y=[x,y,-x-y],[z,w,-z-w]
    T=[a*b for a,b in zip(X,Y)]
    s=[sum(T)-2*T[i]+a for i,a in enumerate([u,v,h])]
    G=Matrix([[T[0],h/2,v/2],[h/2,T[1],u/2],[v/2,u/2,T[2]]])
    P=Matrix([1,1,1])
    for L in [X,Y]:
        for i,j,k in permutations(range(3)):
            A=zeros(3,1)
            A[i],A[j]=L[j],-L[i]
            W=2*(P.T*G*A)[0]*A-(A.T*G*A)[0]*P
            V=Matrix([s[b]*L[(b+1)%3]*L[(b+2)%3] for b in range(3)])
            zero((W-V).subs(h,-sum(T)-u-v))
    V=Matrix([s[i]/X[i] for i in range(3)])
    zero([((V.T*G*V)[0]-sum(s)**2).subs({z:x,w:y})])

def interpolate():
    names=symbols("a b c d e f g h m n p q r Z")
    a,b,c,d,e,f,g,h,m,n,p,q,r,Z=names
    u,v,w,j,l=symbols("u v w j l")
    U=[u,v,w]
    def ansatz(X,Y):
        T=[i*k for i,k in zip(X,Y)]
        F=c*sum(T)+d*sum(U)
        M=zeros(3)
        for I,J,K in permutations(range(3)):
            M[I,I]=e*T[I]+f*(T[J]+T[K])+g*U[I]+h*(U[J]+U[K])
            M[I,J]=m*(T[I]+T[J])+n*T[K]+p*(U[I]+U[J])+q*U[K]+r*(X[I]*Y[J]-X[J]*Y[I])
        return T,F,M
    T,F,M=ansatz([0,1,-1],[l-j,j,-l])
    S=sum(T)+sum(U)
    s=Matrix([[j+l+u,l-j+v,j-l+w]])
    K=Matrix([[l-j,w,-v]])
    assert expand((K*s.T)[0]-(l-j)*S)==0
    L=K*M+Matrix([[2*F*(l-j)-l*(a*S+l*b)+j*(a*S+j*b),l*(a*S+l*b),-j*(a*S+j*b)]])+Z*(l-j)*s
    def coeff(p):
        return Poly(expand(p),u,v,w,j,l).coeffs()
    eq=coeff(L[0])+coeff(L[1].diff(v))+coeff(L[1].diff(w))
    X=[j,l,-j-l]
    T,F,M=ansatz(X,X)
    S=sum(T)+sum(U)
    tr=(6*F+M.trace()+Z*S)*j*l*(-j-l)
    tr+=sum(X[k]*(M[(k+1)%3,(k+2)%3]*U[k]-T[k]*(a*S+T[k]*b)) for k in range(3))
    A=Matrix(eq).jacobian(names)
    B=Matrix(eq+coeff(tr)).jacobian(names)
    assert A[:,:-1].rank()==A.rank()==11
    assert B[:,:-1].rank()==B.rank()==13
    zero(A[:,:-1]*Matrix([2*d,2*c-4*d,c,d,0,-2*d,0,0,d,-d,0,0,d]))
    sol=B.nullspace()[0]
    assert sol[-1]==1 and sol[0]==-2 and sol[1]==8
    row=expand(L.subs(dict(zip(names,sol))))
    zero([row[0],row[1].diff(v),row[1].diff(w),row[2].diff(v),row[2].diff(w)])
    print("Open rank 11, collinear rank 13, solution",sol.T)
    return row,(u,v,w,j,l)

if __name__=="__main__":
    clifford()
    pure()
    print(interpolate()[0])
