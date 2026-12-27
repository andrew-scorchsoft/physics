# autonomous flow in x=ln r. y=(psi,p,A,E,G,kap) kap=k/r^2
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rhs(x,y,q,m2):
    s,p,A,E,G,k=y; j=q*q*A*A*s*s
    rho=-3+E*E+2*G*p*p+2*j+2*m2*s*s
    Gx=k-3*G-rho; FF=2+Gx/G; cx=2*(p*p+j/G); sg=np.sqrt(G)
    return np.array([p,-p*(1+FF+cx)-(q*q*A*A-m2)*s/G,E/sg-A*(cx+FF/2),-2*E+2*q*q*s*s*A/sg,Gx,-2*k])
def lif(q,m2):
    z=1/(1-2*m2/q**2);l2=(z+1)*(z+2)/6;s=np.sqrt(z/(q*q*l2));A=np.sqrt((z-1)/(2*z));G=1/l2
    E=z*A*np.sqrt(G)  # check: A_x=0
    return z,np.array([s,0,A,E,G,0.])
def jac(q,m2,y):
    J=np.zeros((6,6),complex)
    for i in range(6):
        d=y.astype(complex);d[i]+=1e-30j;J[:,i]=rhs(0,d,q,m2).imag/1e-30
    return J.real
if __name__=='__main__':
    for D in (4,6,8,10):
        m2=D*(D-3);print('Delta',D,'sqrt(2m2)',np.sqrt(2*m2),'sqrt(2m2+3)',np.sqrt(2*m2+3))
        for t in (1.01,1.03,1.1,1.2,1.3,1.414,1.6,2):
            q=np.sqrt(2*m2)*t;z,y=lif(q,m2);w=np.linalg.eigvals(jac(q,m2,y));print('  q %.3f q2-2m2 %.3f z %.2f res %.1e'%(q,q*q-2*m2,z,abs(rhs(0,y,q,m2)).max()),np.round(np.sort_complex(w),3))
