import numpy as np, sys
from causal import *
x=np.concatenate([np.geomspace(1e-3,1,60)[:-1],np.linspace(1,400,1600),np.geomspace(400,4000,200)[1:]])
def gcut(N): return basis(N,-x+0j)        # sqrt -> +i sqrt x : above cut
def count(g):
    ph=np.unwrap(np.angle(g)); # x from small to large; C2 runs large->small
    return (ph[0]-ph[-1])/np.pi-1, np.max(np.abs(np.diff(ph)))
def consts(N):
    m1,m3,m5,l3,l5=setup(N); A=np.array([m1,m3,m5,4*np.pi/16*l5]); return A,-2*np.pi*l3
if __name__=='__main__':
    b=4/np.sqrt(6)*np.array([1,-9,16,-8]); G=gcut(3); print('minimal zeros',count(G@b-4/np.sqrt(6)))
    for N in range(4,17):
        G=gcut(N); A,av=consts(N); 
        # vars b, t ; minimise t : Im g_i/w <= t, bounded b
        w=np.minimum(1,x**2)**1.0
        best=None
        for X in (60,100,200,400,4000):
            m=x<=X; I=G.imag[m]/w[m,None]
            r=linprog(np.r_[np.zeros(N+1),1],A_ub=np.c_[I,-np.ones(m.sum())],b_ub=np.zeros(m.sum()),A_eq=np.c_[A,np.zeros(4)],b_eq=[0,0,0,-1],bounds=[(-3e3,3e3)]*(N+1)+[(None,None)],method='highs')
            if r.status!=0: continue
            b=r.x[:-1]; a=av@b; g=a+G@b; c=count(g)
            if best is None or abs(c[0])<abs(best[0]): best=(round(c[0],3),round(c[1],2),X,round(a,3),r.x[-1],np.round(b,3))
        print(N,best,flush=True)
