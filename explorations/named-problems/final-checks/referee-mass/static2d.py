# Theorem 5(c), 2D, K=1/2, density 1, static V = v0 on |x|<a. r = spectral radius of V(x')^2 int g(x,x',t)^2 dt.
# g solves (d_t^2-d_x^2+V)g=delta (characteristic grid). M=g^2+g^2 V^2 * M is time-stepped: growth iff r>1.
import numpy as np, sys
def run(v0,a=1.0,nx=16,T=60.0,MCcheck=False):
    dx=2*a/nx; dt=dx; nt=int(T/dt); L=nt+nx+4
    X=np.arange(-L,L+1)*1.0; 
    # sites on the staggered light-cone lattice: use integer grid with both parities, cell-centre positions
    pos=(np.arange(-L,L+1)+0.5)*dx; V=np.where(np.abs(pos)<a,v0,0.0); box=np.where(V!=0)[0]
    G=np.zeros((nt,nx,nx))
    for c,j in enumerate(box):
        um=np.zeros(2*L+1); u=np.zeros(2*L+1); u[j]=0.5
        G[0,:,c]=u[box]
        for n in range(1,nt):
            up=np.zeros_like(u); av=u  # leapfrog on characteristics, V averaged over neighbours
            up[1:-1]=(u[2:]+u[:-2]) - um[1:-1] - dt*dt*V[1:-1]*0.5*(u[2:]+u[:-2])
            if n==1: up[1:-1]=0.5*(1-dt*dt*V[1:-1]*0.25)*((u[2:]!=0)|(u[:-2]!=0))
            G[n,:,c]=up[box]; um,u=u,up
    # each parity sublattice carries g at half the points: density of points is 1/(2 dx^2), weight 2dx^2
    G2=G**2
    I=G2.sum(0)*2*dt  # time integral on the sublattice
    r=max(abs(np.linalg.eigvals(I*v0**2*dx)))/1.0
    # M from the source at the first cell
    A=G2*v0**2*dx*2*dt; M=np.zeros((nt,nx)); s=nx//2
    lu=np.eye(nx)
    for n in range(nt):
        M[n]=G2[n,:,s]+ (np.einsum('kij,kj->i',A[1:n],M[n-1:0:-1]) if n>1 else 0)
    m=M.sum(1); 
    k=nt//10; f=lambda n:np.log(m[n-k:n].mean())
    rate=(f(nt)-f(nt//2))/((nt-nt//2)*dt)
    return r,rate, np.abs(G[nt-5:]).max()
for v0 in (0.5,1,2,2.5,3,3.5,4,5,-0.2):
    try:
        r,rate,tail=run(v0,T=30.0 if v0>0 else 20.0); print(f"v0={v0}: r={r:.3f} late growth rate of M={rate:+.4f} |g| at end={tail:.2e}")
    except Exception as e: print(v0,e)
