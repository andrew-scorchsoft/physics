# black-hole scaling solutions: aligned charges, h along the common direction; also residual audit of out*.pkl
import sys,time,pickle,glob
from gen2 import *
rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); R=[]
while time.time()-t0<60:
    n=int(rng.choice([3,3,4])); g0=bh(rng); nz=10**rng.uniform(-1.3,0.2)
    G=np.array([np.exp(.4*rng.normal())*(g0+nz*np.linalg.norm(g0)*rng.normal(size=(2,4))/3) for _ in range(n)])
    if min(T(g,g)[0,0] for g in G)<=0 or min(I4(G))<=0: continue
    if n==3:
        k=np.array([sp(G[0],G[1]),sp(G[1],G[2]),sp(G[2],G[0])]); a,b,c=abs(k)
        if not(np.all(k>0)or np.all(k<0)) or a+b<=c or b+c<=a or a+c<=b: continue
        x3=(a*a+c*c-b*b)/2/a; X=np.array([[0,0,0],[a,0,0],[x3,np.sqrt(c*c-x3*x3),0]])/a
    else:
        o=least_squares(fbub(G),rng.normal(size=12),max_nfev=40)
        if o.cost>1e-20: continue
        X=o.x.reshape(4,3)
    e=10**rng.uniform(-4,-.5); X=(X+e*rng.normal(size=X.shape)*nz*.3)*e; hp,N=affine(G,X); z=N@(g0.ravel()/np.linalg.norm(g0)*(.3+3*np.linalg.norm(hp))-hp); h=(hp+z@N).reshape(2,4)
    if not(T(h,h)[0,0]>0 and I4(h)>0): continue
    m,_=minmu(h,G,X); R.append((e,normM(Mmat(h,G,X)),m,abs(bubble(h,G,X)).max()/np.linalg.norm(h)))
R=np.array(R); np.save(f"bhs{sys.argv[1]}.npy",R)
