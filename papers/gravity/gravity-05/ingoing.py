"""Solve the limiting Buchel branches independently in ingoing coordinates.

Match the static amplitudes with two shots. Fit no mode frequencies. A
Chebyshev pencil with both endpoint rows retained selects the regular
solutions. Compare the positive real roots to the tridiagonal spectrum.
See manuscript and arXiv:2011.11509v2 (31), (106)-(109).
"""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
from scipy.linalg import eig,eigh_tridiagonal

def background(a0,a1,delta=1e-8,start=.02,xm=.79):
    def d(x,y):
        f,p=y
        return p, ((x**3+2)*x*p-4*(f*f-1)*f)/(x*x*(1-x**3))
    def run(x,y,output):
        return solve_ivp(d,(x,xm),y,rtol=1e-11,atol=3e-15,method='DOP853',dense_output=output)
    def both(amps,output=False):
        a,b=amps
        fph=4*b*(b*b-1)/3
        x=start
        left=run(x,(a*x**4*(1+2*x**3/3),a*x**3*(4+14*x**3/3)),output)
        right=run(1-delta,(b-delta*fph,fph),output)
        if output:
            def profile(x):
                data=np.where(x<xm,left.sol(np.clip(x,start,xm))[0],right.sol(np.clip(x,xm,1-delta))[0])
                data=np.where(x<start,a*x**4*(1+2*x**3/3),data)
                return np.where(x>1-delta,b-(1-x)*fph,data)
            return profile
        return left.y[:,-1]-right.y[:,-1]
    r=root(both,(a0,a1),tol=1e-11)
    print('amps',r.x,'residual',r.fun, flush=True)
    assert abs(r.fun).max()<1e-7
    return both(r.x,True)

def ef(f,N):
    i=np.arange(N+1)
    x=(1-np.cos(np.pi*i/N))/2
    w=(-1.)**i
    w[[0,-1]]*=.5
    D=(w[None,:]/w[:,None])/(x[:,None]-x[None,:]+np.eye(N+1))
    D-=np.diag(D.sum(axis=1))
    assert abs(D@x-1).max()<1e-7
    V=12*f(x)**2/np.maximum(x,1e-13)
    V[0]=0
    A=(x*(1-x**3))[:,None]*(D@D)+(6-9*x**3)[:,None]*D+np.diag(V-16*x*x)
    B=6*(x[:,None]*D+3*np.eye(N+1))
    vals,vecs=eig(A,B)
    result=[]
    for ind in np.argsort(-vals.real):
        val=vals[ind]
        if val.real<.01 or abs(val.imag)>1e-6: continue
        y=vecs[:,ind].real
        result.append((val.real,int(np.sum(y[1:]*y[:-1]<0))))
    return result
def tri(f,L,N):
    h=L/N
    u=np.arange(1,N)*h
    x=solve_ivp(lambda u,x:1-x**3,(0,L),[0],rtol=3e-13,atol=1e-14,t_eval=u,method='DOP853').y[0]
    V=(1-x**3)/x**2*(6+x**3-12*f(x)**2)
    vals=eigh_tridiagonal(2/h**2+V,-np.ones(N-2)/h**2,select='i',select_range=(0,3),eigvals_only=True)
    return np.sqrt(-vals[vals<0])/3

def run():
    rows=[]
    for i,amps in enumerate([(.914,3.114),(-7.875,6.789),(30.546,11.233)]):
        f=background(*amps)
        fd=tri(f,9,36000)
        assert len(fd)==i+1
        for n in [100,160,250]:
            roots=ef(f,n)
            assert len(roots)==i+1
            for j,(rate,nodes) in enumerate(roots):
                assert nodes==j and abs(rate-fd[j])<2e-6
                rows.append([i,n,nodes,rate,fd[j],abs(rate-fd[j])])
                print(*rows[-1])
    with Path(__file__).with_suffix('.csv').open('w',newline='') as fh:
        w=csv.writer(fh,lineterminator='\n')
        w.writerow('branch degree nodes sigma_ingoing sigma_grid difference'.split())
        w.writerows(rows)

if __name__=='__main__':
    run()
