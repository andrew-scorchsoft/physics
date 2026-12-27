"""2D, density 1, constant kernel K = 1/2 on related pairs, static potential V in |x| < R, zero outside, for ever.
Exact: E G^2 = M, M = g^2 + V^2 g^2 * M, g = averaged Green function (wave equation with V). Growth iff the reproduction number r > 1."""
import numpy as np
from scipy.linalg import solve_triangular
def green(R,V,h,T):        # g[k,i,j]: field at x_i, time k*h, from a unit source at x_j; characteristic grid, exact outgoing walls
    n=int(round(2*R/h)); K=int(T/h); g=np.zeros((K,n,n)); g[0]=np.eye(n)*0; a=np.zeros((n+2,n)); b=np.zeros((n+2,n)); b[1:-1]=np.eye(n)*1.0  # b at t=h: 1/2 over a cone; source smeared over one cell
    b[1:-1]*=.5
    for i in range(n): 
        for j in (i-1,i+1):
            if 0<=j<n: b[j+1,i]=.25
    g[1]=b[1:-1]
    for k in range(2,K):
        c=np.zeros_like(b); w=.5*(b[2:]+b[:-2]); c[1:-1]=(2*w-a[1:-1]-h*h*V*w*1.0)
        c[0]=b[1]; c[-1]=b[-2]; a,b=b,c; g[k]=b[1:-1]
    return g
def sq(g):                 # g^2 averaged over a cell: cells cut by the light cone are half full, the source cell a quarter
    K,n,_=g.shape; i,j=np.indices((n,n)); q=g**2; q[0]=np.eye(n)/16
    for k in range(1,min(K,n)): q[k][abs(i-j)==k]*=2
    return q
def number(R,V,h=.1,T=60):
    g=green(R,V,h,T); return max(abs(np.linalg.eigvals(V*V*h*h*sq(g).sum(0)))),g
def M(g,V,h,T):
    q=sq(g); K=int(T/h); j=g.shape[1]//2; m=np.zeros((K,g.shape[1])); 
    for k in range(K): m[k]=q[k][:,j]+V*V*h*h*np.einsum('kij,kj->i',q[k:0:-1],m[:k]) if k else q[k][:,j]
    return m
if __name__=="__main__":
    print("free check g(late) = 1/2:",green(1,0,.1,20)[-1,5,3], " uniform V=1, g(0,t=5) against J0(5)/2 = -0.0888:",green(8,1.,.1,6)[50,80,80])
    print("reproduction number r (h = 0.1, 0.05)")
    for V in (.5,1.,2.):
        print(f" V={V}:",*[f"R={R}: {number(R,V)[0]:.3f},{number(R,V,.05)[0]:.3f}" for R in (.5,1,2,4)])
    for V,R in ((1.,1),(1.,4),(2.,.5),(2.,2)):
        T=60; g=number(R,V,.1,T)[1]; m=M(g,V,.1,T).mean(1); ts=np.array([5,10,20,30,40,55]); S=np.zeros((400,6)); c=np.zeros(6)
        for s in range(400):
            r=np.random.default_rng(s); n=r.poisson(2*R*T); t=np.sort(r.random(n)*T); x=(2*r.random(n)-1)*R; t=np.r_[0,t]; x=np.r_[0,x]
            K=.5*(t[:,None]-t[None]>abs(x[:,None]-x[None])); e=np.zeros(n+1); e[0]=1; G=(e-solve_triangular(np.eye(n+1)+V*K,e,lower=True))/V
            S[s]=[(G[abs(t-a)<2.5]**2).sum() for a in ts]; c+=[(abs(t-a)<2.5).sum() for a in ts]
        print(f"V={V} R={R}  tau={ts.tolist()}\n  exact  ",*[f"{m[int((a-2.5)*10):int((a+2.5)*10)].mean():.2e}" for a in ts],"\n  measured",*[f"{x:.2e}±{y:.0e}" for x,y in zip(S.sum(0)/c,S.std(0)*400**.5/c)])
