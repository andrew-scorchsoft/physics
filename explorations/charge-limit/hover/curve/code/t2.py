from hv import *
R=float(sys.argv[1]); zh=float(sys.argv[2]); N=int(sys.argv[3])
G=build(R,N,N); q=guess(G,7.,muz(zh))
q,a,zh,ok=newton(G,q,7.,zh,maxit=40); print(a,G.flux(q)/2,R*np.sqrt(1+3*R*R),max(G.xi(q).items(),key=lambda x:x[1]))
if ok: save(G,q,a,zh,f'R{R}_N{N}.pkl')
