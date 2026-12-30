"""L-BLIND script 2: minimise P/P_GR over all positive media (LP over mode speed and coupling angle)."""
import numpy as np
from scipy.optimize import linprog
from l_blind_power import xi
def solve(x, case, cmax=1., local=True, nth=360, cs=None):
    cs=np.linspace(.3,cmax,36) if cs is None else cs
    th=np.pi*np.arange(nth)/nth
    C,TH=np.meshgrid(cs,th,indexing='ij'); c=C.ravel(); p=np.cos(TH).ravel(); t=np.sin(TH).ravel()
    A,Bm,D=p*p,p*t,t*t; Rtt=D; R0t=c**2*(Bm+D); R00=c**4*(A+2*Bm+D)
    n0=c.size; nc=cs.size; z0=np.zeros(n0); zc=np.zeros(nc)
    # vars: scalar residues, vector w, tensor z, free contacts K1, K0t, K00, K00n2
    cost=np.r_[c**-3*(A/3+2.5*x*(p/3+t)**2), .5*cs**-5., cs**-3., 0,0,0,0]
    one=np.ones(nc)
    row=lambda s=z0,w=zc,z=zc,k=(0,0,0,0):np.r_[s,w,z,k]
    Aeq=[row(w=cs**-2.,k=(1,0,0,0)),          # g_perp^2 static = -2
         row(R0t/c**2,k=(0,1,0,0)),           # rho tau = 1/2
         row(R00/c**2,k=(0,0,1,0)),           # rho^2 = 1/2
         row(R00/c**4,k=(0,0,0,1))]           # w^2 rho^2 = -1/2
    b=[-2,.5,.5,-.5]
    if local: # k->0 at fixed w: Z2=sum z ; K1=-2 Z2 ; sum Rtt = Z2/2-K0t ; K00n2=K0t-Z2
        Aeq+=[row(z=2*one,k=(1,0,0,0)), row(Rtt,z=-.5*one,k=(0,1,0,0)), row(z=one,k=(0,-1,0,1))]; b+=[0,0,0]
    Aub=[];bu=[]
    if case in 'AB': Aub.append(-row(Rtt/c**2)); bu.append(-.5) # static (rho,tau) response >=0
    if case=='A': Aub.append(-row(w=cs**-2.,k=(1,0,0,0))); bu.append(0)
    r=linprog(cost,A_ub=Aub or None,b_ub=bu or None,A_eq=Aeq,b_eq=b,
              bounds=[(0,None)]*(n0+2*nc)+[(None,None)]*4,method='highs')
    if r.status: return r.message[:40],None
    X=r.x; big=[(round(c[i],3),round(p[i],3),round(t[i],3),round(X[i],4)) for i in np.where(X[:n0]>1e-7)[0]]
    return r.fun,dict(scalar=big,Z=[(round(cs[i],2),round(X[n0+nc+i],4)) for i in range(nc) if X[n0+nc+i]>1e-7],
                      W=X[n0:n0+nc].sum().round(6),contacts=X[-4:].round(4))
if __name__=='__main__':
    print('A:',solve(xi(.6),'A'))
    for e in (0.,.088,.3,.617,.9,.99):
        x=xi(e); C=solve(x,'C'); B=solve(x,'B'); print(e,'C',C[0],'B',B[0],'1+5xi/4',1+1.25*x)
        if e in (.617,): print(C[1]);print(B[1])
    print('C without locality:',solve(xi(.3),'C',local=False)[0])
    print('C with speeds up to 2, 5:',solve(xi(.3),'C',cmax=2)[0],solve(xi(.3),'C',cmax=5)[0])
