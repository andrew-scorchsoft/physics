"""Step 4: the null equations and (u phi)'=u^2 s', tested on exact linear vacuum waves in flat space.
A sum of plane waves with TT polarisation; everything along the cone x = u n, t = -R + u. Signs and factors only."""
import numpy as np
rng=np.random.default_rng(3)
def tt(khat):
    a=np.cross(khat,rng.normal(size=3)); a/=np.linalg.norm(a); b=np.cross(khat,a)
    c,d=rng.normal(size=2)+1j*rng.normal(size=2)
    return c*(np.outer(a,a)-np.outer(b,b))+d*(np.outer(a,b)+np.outer(b,a))
W=[]
for _ in range(4):
    k=rng.normal(size=3); W.append((np.r_[-np.linalg.norm(k),k],tt(k/np.linalg.norm(k))))   # lower-index k
R=1.
def riem(X):
    r=np.zeros((4,)*4,complex)
    for k,e in W:
        h=np.zeros((4,4),complex); h[1:,1:]=e
        r+=np.exp(1j*k@X)*(-.5)*(np.einsum('b,c,ad->abcd',k,k,h)+np.einsum('a,d,bc->abcd',k,k,h)-np.einsum('a,c,bd->abcd',k,k,h)-np.einsum('b,d,ac->abcd',k,k,h))
    return r.real
def frame(th,ph):
    n=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])
    a=np.array([np.cos(th)*np.cos(ph),np.cos(th)*np.sin(ph),-np.sin(th)]); b=np.array([-np.sin(ph),np.cos(ph),0])
    return n,a,b
def comps(u,th,ph):
    n,a,b=frame(th,ph); X=np.r_[-R+u,u*n]; C=riem(X)
    l=np.r_[1,n]; k=.5*np.r_[1,-n]; T=np.r_[1,0,0,0]; N=np.r_[0,n]; e=np.array([np.r_[0,a],np.r_[0,b]])
    al=np.einsum('abcd,a,Ab,c,Bd->AB',C,l,e,l,e); be=np.einsum('abcd,a,Ab,c,d->A',C,l,e,l,k); rho=np.einsum('abcd,a,b,c,d',C,N,T,N,T)
    return al,be,rho
h=2e-3
def d(f,x): return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)
th,ph=1.1,.7; s,c=np.sin(th),np.cos(th)
def divT(u,th,ph):  # D^B alpha_AB on unit sphere, orthonormal frame
    A=lambda t,p:comps(u,t,p)[0]
    dt=d(lambda t:A(t,ph),th); dp=d(lambda p:A(th,p),ph); a=A(th,ph)
    return np.array([dt[0,0]+dp[0,1]/s+c/s*(a[0,0]-a[1,1]), dt[0,1]+dp[1,1]/s+2*c/s*a[0,1]])
def divV(u):
    B=lambda t,p:comps(u,t,p)[1]
    return d(lambda t:np.sin(t)*B(t,ph)[0],th)/s+d(lambda p:B(th,p)[1],ph)/s
for u in (.4,.9):
    print("(u^4 beta)' - u^3 div alpha:", d(lambda v:v**4*comps(v,th,ph)[1],u)/(u**3)-divT(u,th,ph))
    print("(u^3 C_rtrt)' - u^2 div beta:", d(lambda v:v**3*comps(v,th,ph)[2],u)/u**2-divV(u))
