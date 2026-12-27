from sol import *
# bare branch: start AdS, arclength in a through the fold
for N in (16,24,32,40):
    s=P(N,2); X=np.zeros(5*s.n); 
    c=np.zeros(5*s.n); c[s.n]=1  # fix beta at axis -> lambda: e^beta0 = 1/lam^2
    out=[];r=(X,1.,0.05)
    X[3*s.n:4*s.n]=.05
    r=s.newton(X,1.,.05); 
    amax=0
    lams=np.r_[1.02:4.3:0.08]
    X,qq,a=r; err=0
    for L in lams:
        r=s.newton(X,1.,a,cond=(c,0.,-2*np.log(L))); assert r,L
        X,qq,a=r; ex=np.sqrt((L-1)*(L+3))/L**2; err=max(err,abs(a-ex)); 
    # maximise
    from scipy.optimize import minimize_scalar
    X=None
    r=s.newton(np.r_[np.zeros(3*s.n),np.full(s.n,.05),np.zeros(s.n)],1.,.05)
    for L in np.linspace(1.02,1.37,8): r=s.newton(r[0],1.,r[2],cond=(c,0.,-2*np.log(L)))
    f=lambda L:-s.newton(r[0],1.,r[2],cond=(c,0.,-2*np.log(L)))[2]
    m=minimize_scalar(f,bounds=(1.2,1.5),method='bounded',options=dict(xatol=1e-7))
    d=s.diag(r[0],1.)
    print(N,'max |a-a_exact|',err,'a_max',-m.fun,'lam',m.x,'zz',d['zz'],'sz',d['sz'])
