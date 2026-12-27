from g import *
print("N scaling of each term of (3), eps=0.9")
for nm,ns in [("SOSp",[3,6,12,20]),("SpAF",[4,8,16,32]),("SUSA",[6,12,24,40]),("Laufer",[3,6,12])]:
  for n in ns:
    th=theory(nm,n); ev=Ev(th,.9*np.exp(.4j*pi),-1); u,res=ev.newton(ev.om*th.tst+0j); t=ev.terms(u)
    T=(u/ev.om); x=th.tst; dl=(u-ev.om*x)
    # bound (4) for roots; and first/second order sine sums
    ra=np.array([abs(r@dl)/abs((r@x)-np.round(r@x)) for r in th.pos]).max()*n
    K=2j*pi*ev.eta/ev.om*(th.cb*th.K)@th.cb.T
    X=np.linalg.solve(K,ev.Jm(u))-np.eye(th.rk)
    # orthonormalise for the trace norm
    G=np.linalg.cholesky(th.cb@th.cb.T); Xo=np.linalg.solve(G,(X.T@G)).T if False else G.T@X@np.linalg.inv(G.T)
    tn=np.linalg.svd(Xo,compute_uv=False).sum()
    print(nm,n,"BAE %.0e"%res,"T,quad,sines,-ld:",*("%.4e"%abs(z) for z in t[:4]),"N*dmax %.3f"%(n*t[4]),"max N|a.d|/||a.t|| %.3f"%ra,"trnorm %.4f"%tn,flush=True)
