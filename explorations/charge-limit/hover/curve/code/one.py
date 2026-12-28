# re-solve saved solution at another N on same grid
from hv import *
N=int(sys.argv[1])
for fn in sys.argv[2:]:
    t=time.time(); G0,q0,a0,z0=load(fn); p=dict(G0.par); p.update(N=N,M=N,Nt=N); G=build(**p); q,a,zh,ok=newton(G,transfer(G0,q0,G),a0,z0,verbose=0,maxit=12); X=G.xi(q); m=max(X,key=X.get)
    print(f'{G.R:.6g} N{N} {a:.9f} {zh:.7f} {X[m]:.1e} {m} {ok} t{time.time()-t:.0f}',flush=True)
    if ok: save(G,q,a,zh,f'o_R{G.R:.6g}_N{N}.pkl')
