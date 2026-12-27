from evo import *
De=8.;q=8.; p0=float(sys.argv[1]); eps=float(sys.argv[2]); n=int(sys.argv[3]); tm=float(sys.argv[4])
e=Evo(n,De,q,0.); p,P,d,A0=star(p0,De,q,e.x,{.5:1.29718,.54:1.39743,.35:1.0995}.get(p0)); e.mu=d['mu']; F,N,Q,M,B,A=e.con(p,P); f=B/e.c**2
print('star',p0,'mu %.5f M %.6f Q %.6f'%(d['mu'],d['M'],d['Q']),'grid M %.6f Q %.6f A0/N0 %.5f vs %.5f N0 %.4f'%(M[-1],Q[-1],A[0]/N[0],A0,N[0]),flush=True)
P=P*(1+eps) ; p=p*(1+eps)
t=0;dt=.4*e.dx; k=0; t0=time.time(); nx=0
while t<tm and time.time()-t0<float(sys.argv[5] if len(sys.argv)>5 else 1e9):
    if t>=nx:
        F,N,Q,M,B,A=e.con(p,P); f=B/e.c**2; g=f/(1+e.r**2); i=g.argmin(); K=e.K(p,P); print('t %.2f |psi0| %.4f N0 %.3e min f/(1+r2) %.4e at r %.4f  Kmax %.4g (r %.3f) K(r>rmin) %.4g M %.6f Q %.6f Qin %.4f Min %.4f'%(t,abs(p[0]),N[0],g[i],e.r[i],K.max(),e.r[K.argmax()],K[i:].max(),M[-1],Q[-1],Q[i],M[i]),flush=True); nx+=float(sys.argv[6]) if len(sys.argv)>6 else 1.
        if not np.isfinite(g[i]) or g[i]<2e-4: break
    p,P=e.step(p,P,dt); t+=dt; k+=1
