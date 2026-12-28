"""Interacting vacuum on a sprinkling, 4D massless links, density 1, SJ state.
P_n (lowest order chance of leaving the vacuum, interaction g sum_p h(p) phi_p^n/n! normal ordered) ∝ sum_pq h_p h_q W_pq^n.
Compare with its contact part sum_p h_p^2 W_pp^n (the 'graininess' term), and with the all-point sum."""
import numpy as np,sys,time
def sprinkle(N,d,rng):
    # diamond |t|+|x|<T/2 ; density one
    if d==4: V=N; T=(24*V/np.pi)**.25
    else: V=N; T=(2*V)**.5
    out=[]
    n=0
    while n<N:
        t=rng.uniform(-T/2,T/2,400000);x=rng.uniform(-T/2,T/2,(400000,d-1))
        k=np.abs(t)+np.linalg.norm(x,axis=1)<T/2
        out.append(np.c_[t[k],x[k]]);n+=k.sum()
    p=np.concatenate(out)[:N];return p[np.argsort(p[:,0])],T
def causal(p):
    dt=p[None,:,0]-p[:,None,0];r2=sum((p[None,:,i]-p[:,None,i])**2 for i in range(1,p.shape[1]))
    return ((dt>0)&(dt*dt>r2)).astype(np.float32)
def W4(p):
    C=causal(p);L=C*((C@C)<.5);a=1/(2*np.pi*np.sqrt(6))
    G=a*L.T.astype(float); D=G-G.T   # Delta=G_R-G_A, [phi_x,phi_y]=i Delta
    lam,v=np.linalg.eigh(1j*D);k=lam>1e-12
    return (v[:,k]*lam[k])@v[:,k].conj().T,L
def W2(p,m2=0.):
    C=causal(p).astype(float);N=len(p);a=.5
    K=a*np.linalg.solve(np.eye(N)+a*m2*C,C) if m2 else a*C
    G=K.T;D=G-G.T;lam,v=np.linalg.eigh(1j*D);k=lam>1e-12
    return (v[:,k]*lam[k])@v[:,k].conj().T,C
if __name__=='__main__':
    d=int(sys.argv[1]);m2=float(sys.argv[2])
    for N,R in((500,16),(1000,10),(2000,6),(4000,3),(7000,1)):
        acc=[]
        for r in range(R):
            rng=np.random.default_rng(100*N+r);p,T=sprinkle(N,d,rng)
            W,L=W4(p) if d==4 else W2(p,m2)
            rad=np.linalg.norm(p[:,1:],axis=1);u=(p[:,0]+rad)/(T/2);w=(p[:,0]-rad)/(T/2)
            h=np.where((abs(u)<1)&(abs(w)<1),np.cos(np.pi*u/2)**2*np.cos(np.pi*w/2)**2,0)
            dg=W.diagonal().real;mid=(abs(u)<.5)&(abs(w)<.5)
            row=[dg[mid].mean(),dg.max()]
            for n in(2,3,4):
                Wn=W**n;tot=(h@Wn@h).real;con=(h*h*dg**n).sum();row+=[tot/(h@h),con/(h@h)]
            row.append((W**2).sum().real/ (dg**2).sum());row.append((W**3).sum().real/(dg**3).sum());row.append((W**4).sum().real/(dg**4).sum())
            acc.append(row)
        a=np.mean(acc,0);s=np.std(acc,0)/max(1,R-1)**.5
        print(f"d={d} N={N} T={T:.2f} w_mid={a[0]:.5f}+-{s[0]:.5f} wmax={a[1]:.4f} | smooth window rate/contact: n2 {a[2]:.2e}/{a[3]:.2e}  n3 {a[4]:.2e}+-{s[4]:.0e}/{a[5]:.2e}  n4 {a[6]:.2e}+-{s[6]:.0e}/{a[7]:.2e} | all points ratio n2,n3,n4: {a[8]:.1e} {a[9]:.3f} {a[10]:.3f}",flush=True)
