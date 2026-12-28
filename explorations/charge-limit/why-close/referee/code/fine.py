from sc import *
def bary(xs,w,xn):
    d=xn[:,None]-xs[None]; hit=np.isclose(d,0,atol=1e-13); d[hit]=1; q=w/d; M=q/q.sum(1)[:,None]
    for i in np.where(hit.any(1))[0]: M[i]=hit[i]
    return M
def cw(n): w=np.ones(n);w[0]=w[-1]=.5;return w*(-1.)**np.arange(n)
Nx,Nt=int(sys.argv[1]),int(sys.argv[2]); Lam=float(sys.argv[3]); S=[0.001,.5,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.3,6.6,6.8,6.95]
mu=lambda r:(1+r*r)**-4.
G=Grid(32,16,Lam); u=np.zeros((6,G.nx,G.nt)); u[[0,1,2,4]]=1; h=[]
for a in S:
    if len(h)==0: g=u
    elif len(h)==1: g=u.copy(); g[5]*=a/h[0][0]
    elif len(h)==2: (a1,u1),(a2,u2)=h; g=u2+(u2-u1)*(a-a2)/(a2-a1)
    else:
        (a0,u0),(a1,u1),(a2,u2)=h[-3:]
        g=u0*(a-a1)*(a-a2)/((a0-a1)*(a0-a2))+u1*(a-a0)*(a-a2)/((a1-a0)*(a1-a2))+u2*(a-a0)*(a-a1)/((a2-a0)*(a2-a1))
    u,xi,st=solve(G,a,mu,g,verb=False); assert st<1e-7,(a,st); h.append((a,u))
def up(G,H,u):
    Mx=bary(G.X,cw(G.nx),H.X); n=2*G.nt-1+1; y=np.concatenate([G.yh,-G.yh]); o=np.argsort(y); 
    Mt=bary(y[o],cw(len(y)),H.yh); v=[]
    for f in u: v.append(Mx@np.concatenate([f,f],1)[:,o]@Mt.T)
    return np.array(v)
H=Grid(Nx,Nt,Lam); t=time.time()
(a1,u1),(a2,u2)=h[-2:]; g=u2+(u2-u1)*(6.98945-a2)/(a2-a1)
u,xi,st=solve(H,6.98945,mu,up(G,H,g),verb=False); tr=trap(H,u)
print(Nx,Nt,Lam,os.environ['KA'],'xi',xi,st,{k:round(float(v),6) for k,v in tr.items()},round(time.time()-t),flush=True)
for D in (2,4,5,6,7):
    q,w=thr(H,u,D); print(D,round(q.real/D,6),end='; ')
print(flush=True); np.save(f'f{Nx}_{Nt}_{Lam}.npy',u)
