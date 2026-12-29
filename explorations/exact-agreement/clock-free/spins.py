"""Method C (interacting spins, exact diagonalisation). (i) Same construction as tails.py but for a mixed-field Ising chain, U by direct
integration of random clock paths.  (ii) Strict-range analytic pulses g=exp(kappa(cos-1)): signal survives, closure fails by exp(-c kappa)."""
import numpy as np, functools
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
def op(d,n): return functools.reduce(np.kron,[d.get(i,I) for i in range(n)])
def ex(M):
    e,v=np.linalg.eigh(M); return (v*np.exp(-1j*e))@v.conj().T
nrm=lambda M:np.linalg.norm(M,2)
from scipy.special import erf
if __name__=="__main__":
    n=6; H=[op({x:Z,x+1:Z},n)*.5+.4*op({x:X},n)+.3*op({x:Z},n) for x in range(n-1)]
    sg=.3
    def hh(T,xs,dt=.05):
        lo,hi=T.min()-4*sg,T.max()+4*sg;m=int((hi-lo)/dt)+1;dt=(hi-lo)/m;V=np.eye(2**n,dtype=complex);o={x:0 for x in xs}
        for k in reversed(range(m)):
            c=lo+(k+.5)*dt;h2=ex(dt/2*sum(.5*(1+erf((T[y]-c)/sg))*H[y] for y in range(n-1)));V=V@h2
            for x in xs:o[x]=o[x]+dt*np.exp(-((T[x]-c)/sg)**2)/(sg*np.pi**.5)*V@H[x]@V.conj().T
            V=V@h2
        return o
    def transport(path,step=.1):
        U=np.eye(2**n,dtype=complex)
        for a,b in zip(path[:-1],path[1:]):
            m=int(np.ceil(abs(b-a).max()/step));dT=(b-a)/m
            for k in range(m):
                Tm=a+(k+.5)*dT;xs=[x for x in range(n-1) if dT[x]];o=hh(Tm,xs);U=ex(sum(dT[x]*o[x] for x in xs))@U
        return U
    z=np.zeros(n-1);f=np.full(n-1,.6)
    p1=[z,f]; m1=z.copy();m1[::2]=.3;m2=np.full(n-1,.3);m3=m2.copy();m3[1::2]=.6; p2=[z,m1,m2,m3,f]
    Ue=ex(.6*sum(H))
    for step in (.1,.05,.025):
      U1,U2=transport(p1,step),transport(p2,step)
      print("step",step,"interacting chain, two clock paths: |U1-U2|=%.1e, |U1-exp(-iHt)|=%.1e"%(nrm(U1-U2),nrm(U1-Ue)))
    o=hh(.2*np.arange(n-1.),[0])[0]
    print("tail of hhat_0: |[hhat_0,Y_y]| for y=1..5:",["%.1e"%nrm(o@op({y:Y},n)-op({y:Y},n)@o) for y in range(1,n)])
    # (ii) analytic pulses, swap gates
    n=6;S=[(op({x:X,x+1:X},n)+op({x:Y,x+1:Y},n)+op({x:Z,x+1:Z},n)-np.eye(2**n))/2 for x in range(n-1)]  # exp(-i pi/2 S) ~ swap
    P=4.
    from scipy.special import ive
    def g(x,T,k): return (np.pi/2)*np.exp(k*(np.cos(2*np.pi*(T-(0 if x%2==0 else 2))/P)-1))/(P*ive(0,k))
    def go(paths,k,h=.05):
        U=np.eye(2**n,dtype=complex);T=np.full(n-1,-1.)
        for (tgt) in paths:
            while np.any(abs(tgt-T)>1e-9):
                d=np.clip(tgt-T,-h,h);Tm=T+d/2
                U=ex(sum(d[x]*g(x,Tm[x],k)*S[x] for x in range(n-1)))@U;T=T+d
        return U
    top=3.;print("kappa  closure defect  path spread  signal |[X_0(t),Z_y]|, y=0..5")
    a=np.linspace(-1,3,161)
    for k in (2,5,10,20,40,80):
        flat=[np.full(n-1,top)]
        zig=[]; t=-1.
        while t<top-1e-9:
            m=np.full(n-1,t);m[::2]=t+.5;zig+= [m,np.full(n-1,t+.5)];t+=.5
        # maximally tilted but admissible (|dT|<=0.95): even clocks lead by .95
        lead=[]; e=-1.+.95; m=np.full(n-1,-1.);m[::2]=e;lead.append(m.copy())
        for t in np.arange(-.9,top+.001,.1):
            m=np.full(n-1,t);m[::2]=min(top,t+.95);lead.append(m.copy())
        lead.append(np.full(n-1,top))
        U1,U3=go(flat,k),go(lead,k)
        A=U1@op({0:X},n)@U1.conj().T
        dd=max(g(0,t,k)*g(1,u,k) for t in a for u in a if abs(t-u)<=1)
        print(f"{k:4d}   {dd:.2e}        {nrm(U1-U3):.2e}     ",["%.2f"%nrm(A@op({y:Z},n)-op({y:Z},n)@A) for y in range(n)])
