# F'(0) at the basic solution for N=4 SYM with B,C,D (and A) algebras; eq. Fmap of 2612.35637 re-derived
import numpy as np, sys
def roots(ty,N):
    R=[]
    e=np.eye(N,dtype=int)
    for i in range(N):
        for j in range(N):
            if i<j:
                R+= [e[i]-e[j]]
                if ty!='A': R+=[e[i]+e[j]]
    if ty=='B': R+=list(e)
    if ty=='C': R+=list(2*e)
    return np.array(R)
def data(ty,N):
    if ty=='A': h=N; r=np.array([(N+1-2*(j+1))/2 for j in range(N)]);g=1
    if ty=='B': h=2*N-1; r=np.array([N-j-.5 for j in range(N)]);g=1
    if ty=='C': h=N+1; r=np.array([N-j for j in range(N)],float);g=2   # Weyl vector in e-basis
    if ty=='D': h=2*N-2; r=np.array([N-1-j for j in range(N)],float);g=1
    return h,r,g
def F1(ty,N,eps,phase,a,L=60):
    R=roots(ty,N);h,r,g=data(ty,N)
    # t: gamma*sum v_j t_j = <rho,v>/h  -> t=r/(g h)
    t=r/(g*h); tr=R@t
    om=eps*np.exp(1j*phase); q=np.exp(-2j*np.pi/om)
    y=[np.exp(-2j*np.pi*x/om) if 0 else np.exp(-2j*np.pi*x/om) for x in a]
    eta=-1 if abs(sum(a)-1)<1e-9 else 1
    f=np.zeros(len(tr),complex)
    for l in range(1,L):
        c=sum(-yy**l+(q/yy)**l for yy in y)/(1-q**l)
        f+=c*np.cos(2*np.pi*l*tr)
    M=np.einsum('ri,r,rj->ij',R,2*f,R)  # +-rho
    F=np.eye(N)+eta/(g*h)*M
    pred=[np.prod([1-yy**n for yy in y])/(1-q**n) for n in range(1,40)]
    return F,min(abs(np.array(pred))),pred
if __name__=='__main__':
    a=(0.27,0.33,0.40)
    for eps in (0.5,1.0,1.82,3.0,5.0):
        for ty in 'ABCD':
            out=[]
            for N in (10,20,40,80):
                F,m,p=F1(ty,N,eps,2.0,a)
                if ty=='A':
                    P=np.eye(N)-1/N; F=P@F@P+1/N
                Fi=np.linalg.inv(F); out.append((round(np.linalg.norm(Fi,np.inf),4),round(min(abs(np.linalg.eigvals(F))),4)))
            print(eps,ty,out,'predicted min eig',round(m,4))
    # product identity
    print('prod 4sin^2(pi<a,rho>/h)/h^rank')
    for ty in 'ABCD':
        o=[]
        for N in (4,6,9,14):
            R=roots(ty,N);h,r,g=data(ty,N); x=R@(r/(g*h)); rk=N-1 if ty=='A' else N
            o.append(round(np.exp(np.sum(np.log(4*np.sin(np.pi*x)**2))-rk*np.log(h)),6))
        print(ty,o)
