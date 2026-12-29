# One-loop quadratic-cutoff pull of exactly diffeomorphism-invariant linear gravity on a speed mismatch zeta
# L_m = 1/2 sqrt g (g^{mn} + zeta n^m n^n) dphi dphi ; flat background, Euclidean, general linear gauge (alpha,beta), massless
import numpy as np, itertools
d=np.eye(4); n=np.array([1.,0,0,0])
idx=[(i,j) for i in range(4) for j in range(i,4)]
E=[]
for i,j in idx:
    m=np.zeros((4,4)); m[i,j]+=1; m[j,i]+=1
    E.append(m/np.linalg.norm(m))
E=np.array(E)
def quad(h,k,q,al,be):
    # bilinear form a(h,k) with action 1/2 a(h,h); normalised so TT part = q^2 h.h (kappa^2=32 pi G)
    q2=q@q; hq=h@q; kq=k@q; th=np.trace(h); tk=np.trace(k)
    fp=q2*np.sum(h*k)-2*hq@kq+(q@hq)*tk+(q@kq)*th-q2*th*tk
    F=hq-(1+be)/4*q*th; G=kq-(1+be)/4*q*tk
    return fp+2/al*F@G
def prop(q,al,be):
    M=np.array([[quad(a,b,q,al,be) for b in E] for a in E])
    P=np.linalg.inv(M)
    return np.einsum('ab,aij,bkl->ijkl',P,E,E)   # <h_ij h_kl> times 1 (unit q => 1/q^2)
def K1(h,z,var):
    t=np.trace(h); K=0.5*t*d-h
    if var=='A': K=K+z*0.5*t*np.outer(n,n)              # n^mu fixed, upper index
    if var=='L':                                        # n_mu fixed, lower: g^{ma}g^{nb}n_a n_b
        v=h@n; K=K+z*(0.5*t*np.outer(n,n)-np.outer(v,n)-np.outer(n,v))
    if var=='N':                                        # unit normal: g^{ma}n_a g^{nb}n_b/g^{00}
        v=h@n; K=K+z*(0.5*t*np.outer(n,n)-np.outer(v,n)-np.outer(n,v)+h[0,0]*np.outer(n,n))
    return K
def Kfull(h,z,var):
    g=d+h; gi=np.linalg.inv(g); s=np.sqrt(np.linalg.det(g))
    u=gi@n
    B={'A':np.outer(n,n),'L':np.outer(u,u),'N':np.outer(u,u)/gi[0,0]}[var]
    return s*(gi+z*B)
e=1e-3
def K2tensor(z,var):
    # second-order coefficient by central differences, on basis E
    N=len(E); T=np.zeros((N,N,4,4)); K0=Kfull(np.zeros((4,4)),z,var)
    f=lambda h:Kfull(h,z,var)
    D=[(f(e*E[a])+f(-e*E[a])-2*K0)/e**2/2 for a in range(N)]
    for a in range(N):
        T[a,a]=D[a]
        for b in range(a):
            s=(f(e*(E[a]+E[b]))+f(-e*(E[a]+E[b]))-2*K0)/e**2/2
            T[a,b]=T[b,a]=(s-D[a]-D[b])/2
    return T
# S^3 quadrature: exact for polynomials of the degree needed (24-cell + 16-cell+ tesseract design is only deg 5/7): use Gauss product
def sphere():
    x,w=np.polynomial.legendre.leggauss(10); pts=[];ws=[]
    # q0=cos c, weight sin^2 c dc -> Chebyshev 2nd kind
    N=10; c=np.pi*np.arange(1,N+1)/(N+1); wc=np.sin(c)**2/np.sum(np.sin(c)**2)
    ph=2*np.pi*np.arange(12)/12
    for ci,wi in zip(c,wc):
        for xj,wj in zip(x,w):
            for p in ph:
                s=np.sqrt(1-xj**2); pts.append([np.cos(ci),np.sin(ci)*s*np.cos(p),np.sin(ci)*s*np.sin(p),np.sin(ci)*xj]); ws.append(wi*wj/2/12)
    return np.array(pts),np.array(ws)
P,W=sphere()
def M(z,al,be,var,T):
    out=np.zeros((4,4))
    for q,w in zip(P,W):
        Mq=np.array([[quad(a,b,q,al,be) for b in E] for a in E]); G=np.linalg.inv(Mq)
        tad=np.einsum('ab,abij->ij',G,T)
        V=np.array([K1(a,z,var)@q for a in E])
        rb=np.einsum('ab,ai,bj->ij',G,V,V)/(1+z*q[0]**2)
        out+=w*(tad-rb)
    return out
if __name__=='__main__':
    q=P[17]; al=2.;  # check propagator against closed form at beta=1
    a=prop(q,al,1.); I=np.einsum('ik,jl->ijkl',d,d)
    cf=.5*(I+I.transpose(0,1,3,2)-np.einsum('ij,kl->ijkl',d,d))
    qq=np.outer(q,q); t=np.einsum('ik,jl->ijkl',d,qq); t=t+t.transpose(1,0,2,3); t=t+t.transpose(0,1,3,2)
    print('propagator check',abs(a-cf-(al-1)*.5*t).max())
    z=0.01
    print('d ln zeta(IR)/d(2 G Lambda^2/pi) : positive = mismatch grows toward long distance')
    for var in 'ALN':
        T0=K2tensor(0,var); Tz=K2tensor(z,var); Tm=K2tensor(-z,var)
        for al,be in [(1,1),(0.01,1),(3,1),(1,0),(1e-2,0),(1e-2,-1),(1,-1),(1,2)]:
            m0=M(0,al,be,var,T0); mp=M(z,al,be,var,Tz); mm=M(-z,al,be,var,Tm)
            iso=abs(m0[0,0]-m0[1,1])
            f=lambda m,zz:(m[0,0]-m[1,1])-zz*m[1,1]
            print(var,al,be,'covariant at zeta=0:',f'{iso:.1e}','pull',round((f(mp,z)-f(mm,-z))/(2*z),4))
