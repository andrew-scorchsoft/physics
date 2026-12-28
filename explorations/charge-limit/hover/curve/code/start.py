from hv import *
for N in (12,16,20,24):
    G=build(.3,N,N)
    if N==12: q=guess(G,7.5,muz(.88)); a,zh=7.5,.88
    else: q=transfer(G0,q,G)
    q,a,zh,ok=newton(G,q,a,zh,verbose=0,maxit=40); X=G.xi(q); print(N,ok,'%.9f %.8f'%(a,zh),{k:float('%.1e'%v) for k,v in X.items()},flush=True); G0=G
    save(G,q,a,zh,f'c_R0.3_N{N}.pkl')
