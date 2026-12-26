"""Neutral scalar examples. Derive the scalar Hessian from U, then solve the
Schroedinger problem without using the trial identity in the numerical solver.
No import from the other paper. Change the UV condition as a negative control.
"""
from pathlib import Path
import csv
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.linalg import eigh_tridiagonal

def model(m, n=2):
    b=sp.Symbol('b', positive=True)
    d=n+1
    c=sp.Rational(2,5)
    C=1/(sp.Rational(1,d)-c/(d+2*m))
    D=1-c*b**(2*m)
    q=1/D
    f=1-C*(b**d/d-c*b**(d+2*m)/(d+2*m))
    v=sp.factor(q*f)
    e=2*sp.sqrt(n*m*c)*b**m/sp.sqrt(D)
    r=v/b**d
    def phi_derivative(g):
        return sp.cancel(b*g.diff(b)/e)
    U=sp.factor(n*q*(b*v.diff(b)-d*v))
    Uh=phi_derivative(phi_derivative(U))
    assert sp.simplify(Uh.subs(b,0)-m*(m-d))==0
    assert sp.simplify((r*e).diff(b)-phi_derivative(U)/(q*b**(d+1)))==0
    # Reduced operator and change of measure, computed from action data.
    M=Uh/(q*b**(d+1))-(r*e**2/n).diff(b)
    V=sp.factor(b**n*v*M + n*(n+2)*v**2/(4*b**2)-n*v*v.diff(b)/(2*b))
    trial=b**(-sp.Rational(n,2))*e*sp.sqrt(f)
    assert sp.factor(V-v*(v*trial.diff(b)).diff(b)/trial+C**2*b**(2*n)/4)==0
    # Remove the apparent horizon cancellation in |trial|^2 dz.
    weight=sp.cancel(e**2/(q*b**n))
    num,den=[quad(sp.lambdify(b,weight*g,'numpy'),0.,1.)[0] for g in [b**(2*n),1]]
    return float(C),np.sqrt(num/den),*[sp.lambdify(b,g,'numpy') for g in [v,V,trial]]

def solve(m):
    C,lower,v,V,trial=model(m)
    traj=solve_ivp(lambda z,y: v(y),[0.,12.],[0.],method='DOP853',max_step=.025,
                   dense_output=True,atol=1e-14,rtol=2e-13)
    assert traj.success
    data=[]
    for L,N in [(8,800),(8,1600),(12,2400),(12,4800),(12,9600)]:
        for uv in (['N','D'] if m==1 else ['D']):
            h=L/N
            # Half-cell sites. Even/odd extensions at left; odd at right.
            z=(np.arange(N)+.5)*h
            b=traj.sol(z)[0]
            diag=2/h**2+V(b)
            diag[0]+=(-1 if uv=='N' else 1)/h**2
            diag[-1]+=1/h**2
            vals,vecs=eigh_tridiagonal(diag,-np.ones(N-1)/h**2,
                                         select='i',select_range=(0,1))
            omega=2*np.sqrt(max(0.,-vals[0]))/C
            if m==3 or uv=='N':
                assert lower-1e-4<omega<1.00001
                if N==9600:
                    y=vecs[:,0]
                    t=trial(b)
                    np.savetxt(Path(__file__).with_name(f'wave-{m}.csv'),
                               np.c_[z,t/max(t),abs(y)/max(abs(y))][:3600:10],
                               delimiter=',',header='z,dilation,ground',comments='')
            data.append((m,uv,L,N,C,lower,*vals,omega))
            print(data[-1])
    return data

if __name__=='__main__':
    rows=solve(1)+solve(3)
    with Path(__file__).with_name('modes.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Delta','UV','length','cells','gamma','trial_ratio',
                    'omega_sq_0','omega_sq_1','growth_ratio'])
        w.writerows(rows)
