# 1702.00017 model: n=3, BF-saturating, V->U=-3(3+cosh(2phi/sqrt3)), bc B=xi A (A log coefficient)
from core import *
g=2/np.sqrt(3);U=lambda f:-3*(3+np.cosh(g*f));U1=lambda f:-3*g*np.sinh(g*f);U2=lambda f:-3*g*g*np.cosh(g*f);n=3;L=9.
xs=np.linspace(-1e-4,-L,3000)
def ab(S):
    x=S.t[-1];b2=np.exp(-2*x); A=-(S.y[1,-1]-2*S.y[0,-1])*b2; B=S.y[0,-1]*b2+A*x; return A,B
print('phi_h  xihat  xi_chi  z(their)  cs2  n*cs2  bound  friedrichs_ok robin_stable')
for ph in (.02,.1,.3,.6,1,1.5,2,2.5,3,4,5,6):
    h=1e-4;Y=[]
    for e in(-h,0,h):
        S=sol(U,U1,U2,n,ph+e,L,xs=xs);o=obs(U,n,ph+e,S);Y.append((*ab(S),np.log(o['T']),o['delta'],S.y[0]))
    A,B=Y[1][:2];dA,dB,dT=[(Y[2][i]-Y[0][i])/(2*h) for i in range(3)];xi=B/A
    # fixed xi_phys: xi_phys=(B+lam A)/A -> dxi/dph*dph/dlam = -1
    dxi=dB/A-B*dA/A**2; dph=-1/dxi; cs=(1-dT*dph)/n; chi=Y[2][4]-Y[0][4]
    fr=(not np.any(chi[1:]*chi[:-1]<0)) and dA>0
    print(ph,'%.4f %.4f %.5f | %.5f %.5f'%(xi,dB/dA,cs,cs*3,Y[1][3]/6-1/3),fr,fr and xi>dB/dA)
