from hv import *
np.set_printoptions(linewidth=170,precision=3)
G0,q0,a0,z0=load('R0.3_N12.pkl')
for N in (16,20,24,28):
    G=build(.3,N,N); q,a,zh,ok=newton(G,transfer(G0,q0,G),a0,z0,verbose=0); print(N,ok,'%.9f %.8f'%(a,zh),{k:float('%.1e'%v) for k,v in G.xi(q).items()},flush=True)
    save(G,q,a,zh,f'R0.3_N{N}.pkl')
